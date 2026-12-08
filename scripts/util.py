"""Funcoes de apoio: leitura/escrita NetCDF, climatologia diaria, mascaras, OCM."""
import json
import warnings

import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.path import Path as MplPath

R_TERRA = 6371.0


# --------------------------------------------------------------------------- E/S
def abrir(caminho, **kw):
    """Abre NetCDF. Brutos (NetCDF-3) com scipy, tratados (NetCDF-4) com h5netcdf.
    (A biblioteca netCDF4 nao abre caminhos com acento no Windows.)"""
    with open(caminho, "rb") as f:
        engine = "scipy" if f.read(3) == b"CDF" else "h5netcdf"
    return xr.open_dataset(caminho, engine=engine, **kw)


def salvar(ds, caminho, silencioso=False):
    enc = {v: {"zlib": True, "complevel": 4} for v in ds.data_vars}
    ds.to_netcdf(caminho, engine="h5netcdf", encoding=enc)
    if not silencioso:
        print(f"  salvo {caminho.name} ({caminho.stat().st_size / 1e6:.1f} MB)")


# ------------------------------------------------------------------ climatologia
def doy366(tempo):
    """Dia do ano em calendario de 366 dias (29/fev = 60 sempre; em anos nao
    bissextos o dia 60 nao existe). Mantem cada data na mesma posicao do ano."""
    t = pd.DatetimeIndex(tempo)
    doy = t.dayofyear.values.copy()
    doy[(~t.is_leap_year) & (t.month > 2)] += 1
    return doy


def _suavizar_circular(a, janela):
    """Media movel circular ao longo do eixo 0 (366 dias)."""
    if janela <= 1:
        return a
    m = janela // 2
    ext = np.concatenate([a[-m:], a, a[:m]], axis=0)
    cs = np.cumsum(np.insert(ext, 0, 0, axis=0), axis=0)
    return (cs[janela:] - cs[:-janela]) / janela


def clim_diaria(dados, tempo, ano_ini, ano_fim, meia_janela=5, suav=31, pctl=90):
    """Climatologia diaria (media e percentil) ao estilo Hobday et al. (2016).

    Para cada dia do ano usa todos os dias do periodo-base dentro de
    +-meia_janela dias (janela de 11 dias do artigo); depois suaviza com media
    movel de `suav` dias. O artigo recomenda uma janela movel de 30 dias; usa-se
    31 para a media ficar centrada no dia, como no codigo de referencia dos
    autores (github.com/ecjoliver/marineHeatWaves).
    `dados` tem o tempo no eixo 0. Retorna (media, percentil), eixo 0 = 366 dias.
    """
    t = pd.DatetimeIndex(tempo)
    base = (t.year >= ano_ini) & (t.year <= ano_fim)
    d = dados[base]
    doy = doy366(t[base])
    forma = (366,) + dados.shape[1:]
    media = np.full(forma, np.nan, dtype="float32")
    perc = np.full(forma, np.nan, dtype="float32")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # celulas sem dado
        for k in range(1, 367):
            if k == 60:  # 29/fev: interpolado depois
                continue
            dist = np.abs(doy - k)
            dist = np.minimum(dist, 366 - dist)
            amostra = d[dist <= meia_janela]
            media[k - 1] = np.nanmean(amostra, axis=0)
            perc[k - 1] = np.nanpercentile(amostra, pctl, axis=0)
    for a in (media, perc):
        a[59] = 0.5 * (a[58] + a[60])
    return (_suavizar_circular(media, suav).astype("float32"),
            _suavizar_circular(perc, suav).astype("float32"))


# ---------------------------------------------------------------------- mascaras
def pesos_area(lat, mascara2d):
    """Pesos cos(lat) para media espacial, zerados fora da mascara."""
    w = np.cos(np.deg2rad(lat))[:, None] * np.ones(mascara2d.shape)
    return np.where(mascara2d, w, 0.0)


def media_regional(dados, lat, mascara2d):
    """Media espacial ponderada pela area (tempo no eixo 0), ignorando NaN."""
    w = pesos_area(lat, mascara2d)[mascara2d]   # pesos so das celulas da mascara
    d = dados[:, mascara2d]                     # (tempo, n. de celulas da mascara)
    valido = np.isfinite(d)
    soma = np.where(valido, d * w, 0.0).sum(axis=1)
    peso = (valido * w).sum(axis=1)
    return soma / np.where(peso > 0, peso, np.nan)


def mascara_geojson(geojson_txt, lat, lon):
    """Mascara booleana (lat, lon) dos centros de celula dentro dos poligonos."""
    gj = json.loads(geojson_txt)
    lon2, lat2 = np.meshgrid(lon, lat)
    pts = np.column_stack([lon2.ravel(), lat2.ravel()])
    dentro = np.zeros(len(pts), dtype=bool)
    for feat in gj["features"]:
        g = feat["geometry"]
        polis = [g["coordinates"]] if g["type"] == "Polygon" else g["coordinates"]
        for poli in polis:
            d = MplPath(np.asarray(poli[0])[:, :2]).contains_points(pts)
            for furo in poli[1:]:
                d &= ~MplPath(np.asarray(furo)[:, :2]).contains_points(pts)
            dentro |= d
    return dentro.reshape(lat2.shape)


def faixa_costeira(oceano2d, lat, lon, terra_ref2d, dist_km):
    """Celulas oceanicas a ate dist_km de alguma celula de terra de referencia."""
    lon2, lat2 = np.meshgrid(np.deg2rad(lon), np.deg2rad(lat))
    tl, tn = lat2[terra_ref2d], lon2[terra_ref2d]
    saida = np.zeros(oceano2d.shape, dtype=bool)
    for i, j in zip(*np.where(oceano2d)):
        a = (np.sin((tl - lat2[i, j]) / 2) ** 2
             + np.cos(tl) * np.cos(lat2[i, j]) * np.sin((tn - lon2[i, j]) / 2) ** 2)
        saida[i, j] = (2 * R_TERRA * np.arcsin(np.sqrt(a))).min() <= dist_km
    return saida


# --------------------------------------------------------------------------- OCM
def detectar_ocm(tempo, tsm, clim, limiar, dur_min=5, gap_max=2):
    """Eventos de onda de calor marinha numa serie diaria (Hobday et al., 2016):
    TSM > limiar (p90) por >= dur_min dias; eventos separados por <= gap_max
    dias sao unidos. Retorna (DataFrame de eventos, vetor booleano de dias em OCM).
    Intensidades (maxima, media, acumulada) relativas a media climatologica,
    como na Tabela 2 do artigo."""
    t = pd.DatetimeIndex(tempo)
    acima = np.asarray(tsm > limiar)
    # blocos de dias consecutivos acima do limiar
    borda = np.diff(np.concatenate([[0], acima.astype(int), [0]]))
    ini, fim = np.where(borda == 1)[0], np.where(borda == -1)[0] - 1
    blocos = [(a, b) for a, b in zip(ini, fim) if b - a + 1 >= dur_min]
    unidos = []
    for a, b in blocos:
        if unidos and a - unidos[-1][1] - 1 <= gap_max:
            unidos[-1] = (unidos[-1][0], b)
        else:
            unidos.append((a, b))
    em_ocm = np.zeros(len(t), dtype=bool)
    linhas = []
    for n, (a, b) in enumerate(unidos, 1):
        em_ocm[a:b + 1] = True
        anom = np.asarray(tsm[a:b + 1] - clim[a:b + 1])
        k = int(np.argmax(anom))
        linhas.append(dict(
            evento=n, inicio=t[a], fim=t[b], pico=t[a + k],
            duracao_dias=b - a + 1,
            int_max=round(float(anom[k]), 3),
            int_media=round(float(anom.mean()), 3),
            int_acumulada=round(float(anom.sum()), 2)))
    return pd.DataFrame(linhas), em_ocm


def detectar_ocm_grade(tempo, tsm, clim, p90, oceano):
    """Deteccao ponto a ponto: repete `detectar_ocm` em cada celula do oceano,
    comparando a TSM da celula com a climatologia e o p90 da propria celula
    (como em Hobday et al., 2016).

    tsm: (tempo, lat, lon); clim e p90: (366 dias, lat, lon); oceano: (lat, lon).
    Retorna (tabela com os eventos de todas as celulas, com as colunas i e j
    indicando a linha/coluna da grade; campo booleano (tempo, lat, lon) de dias
    em OCM)."""
    doy = doy366(tempo)
    em_ocm = np.zeros(tsm.shape, dtype=bool)
    tabelas = []
    for i, j in zip(*np.where(oceano)):
        eventos, em_ocm[:, i, j] = detectar_ocm(
            tempo, tsm[:, i, j], clim[doy - 1, i, j], p90[doy - 1, i, j])
        tabelas.append(eventos.assign(i=i, j=j))
    return pd.concat(tabelas, ignore_index=True), em_ocm


def resumo_anual_ocm(eventos, em_ocm, tempo, oceano):
    """Estatisticas de OCM por ano e por celula, a partir da tabela de eventos.

    Segue as regras da funcao `blockAverage` do codigo de referencia dos
    autores de Hobday et al. (2016), com blocos de 1 ano:
    github.com/ecjoliver/marineHeatWaves (arquivo marineHeatWaves.py).

      n_eventos     - numero de eventos iniciados no ano (frequencia)    [count]
      dias_ocm      - numero de dias do ano em OCM                       [total_days]
      duracao_media - duracao media dos eventos iniciados no ano (dias)  [duration]
      int_media     - media das intensidades medias dos eventos (graus C) [intensity_mean]
      int_max       - media das intensidades maximas (picos) dos eventos
                      do ano (graus C)                                    [intensity_max]
      int_max_max   - maior intensidade maxima (maior pico) do ano (graus C)
                                                                          [intensity_max_max]
      int_acumulada - soma das intensidades acumuladas dos eventos do ano
                      (graus C x dia)                                     [total_icum]
    Entre colchetes, o nome correspondente no codigo dos autores.

    Como no codigo dos autores: um evento conta no ano em que COMECA ("MHW
    year defined by start year"); os dias em OCM contam no ano do calendario
    em que caem; anos sem evento ficam com 0 em n_eventos, dias_ocm e
    int_acumulada, e sem valor (NaN) em duracao e intensidades.
    Retorna (vetor de anos, dicionario de campos (ano, lat, lon))."""
    ano_do_dia = pd.DatetimeIndex(tempo).year
    anos = np.unique(ano_do_dia)
    forma = (len(anos),) + oceano.shape
    nomes = ("n_eventos", "dias_ocm", "duracao_media", "int_media", "int_max",
             "int_max_max", "int_acumulada")
    campos = {nome: np.full(forma, np.nan, dtype="float32") for nome in nomes}

    for n, ano in enumerate(anos):
        campos["dias_ocm"][n] = em_ocm[ano_do_dia == ano].sum(axis=0)
    campos["n_eventos"][:] = 0
    campos["int_acumulada"][:] = 0

    # cada evento entra no ano em que comeca (como no codigo dos autores)
    tab = (eventos.assign(ano=eventos["inicio"].dt.year)
           .groupby(["ano", "i", "j"])
           .agg(n_eventos=("duracao_dias", "size"),
                duracao_media=("duracao_dias", "mean"),
                int_media=("int_media", "mean"),
                int_max=("int_max", "mean"),       # media dos picos do ano
                int_max_max=("int_max", "max"),    # maior pico do ano
                int_acumulada=("int_acumulada", "sum"))
           .reset_index())
    n = tab["ano"].values - anos[0]
    for nome in nomes:
        if nome != "dias_ocm":
            campos[nome][n, tab["i"].values, tab["j"].values] = tab[nome].values
    for nome in nomes:                      # sem valor sobre o continente
        campos[nome][:, ~oceano] = np.nan
    return anos, campos

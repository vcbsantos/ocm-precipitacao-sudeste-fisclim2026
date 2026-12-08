"""Tratamento dos dados de TSM (OISST) e precipitacao (CHIRPS).

Etapas
  1. Junta os arquivos anuais, padroniza nomes/coordenadas e faz controle de
     qualidade (dias faltantes, valores fora de faixa, celulas sem dado).
  2. TSM: climatologia diaria e percentil 90 (base CLIM_INI-CLIM_FIM, janela de
     11 dias - Hobday et al., 2016; suavizacao por media movel de 31 dias) e
     anomalia diaria, por ponto de grade.
  3. OCM ponto a ponto (Hobday et al., 2016): a deteccao e feita em cada celula
     do oceano. Depois, estatisticas por ano (frequencia, duracao, intensidade)
     e a media delas na faixa costeira do Sudeste, para os periodos de
     config.PERIODOS.
  4. Precipitacao: mascara da Regiao Sudeste (malha IBGE), acumulados mensais,
     climatologia mensal, anomalias (mm e %), e serie diaria regional.

Saidas em dados/tratados/ (NetCDF-4 comprimido e CSV).

Uso:  python -X utf8 02_tratar_dados.py
"""
import numpy as np
import pandas as pd
import requests
import xarray as xr

import config as c
import util as u

IBGE = ("https://servicodados.ibge.gov.br/api/v3/malhas/regioes/3"
        "?formato=application/vnd.geo%2Bjson&qualidade=intermediaria&intrarregiao=UF")
qc = []


def log(msg=""):
    print(msg, flush=True)
    qc.append(msg)


def carregar(nome, var, ren, interp_max=2):
    """Le os arquivos anuais e devolve DataArray (time, lat, lon) float32 em
    calendario diario completo. Dias ausentes na origem sao registrados e, se a
    falha tiver ate `interp_max` dias, preenchidos por interpolacao linear no
    tempo (interp_max=0 deixa como NaN)."""
    partes = []
    for ano in range(c.ANO_INI, c.ANO_FIM + 1):
        ds = u.abrir(c.DIR_BRUTO / nome / f"{nome}_{ano}.nc", decode_times=False)
        ds = ds.rename({k: v for k, v in ren.items() if k in ds.variables})
        if "julian" in ds["time"].attrs.get("units", "").lower():   # CHIRPS/IRI
            t = pd.to_datetime(ds["time"].values.astype("float64") - 2440587.5,
                               unit="D", origin="unix")
        else:
            t = xr.decode_cf(ds[["time"]]).indexes["time"]
        da = ds[var].squeeze(drop=True).load()
        partes.append(da.assign_coords(time=t.round("h").normalize()))
        ds.close()
    da = xr.concat(partes, "time").sortby("lat").astype("float32")
    completo = pd.date_range(f"{c.ANO_INI}-01-01", f"{c.ANO_FIM}-12-31", freq="D")
    if da.indexes["time"].has_duplicates:
        raise ValueError(f"{nome}: datas duplicadas")
    faltam = completo.difference(da.indexes["time"])
    da = da.reindex(time=completo)
    if len(faltam):
        log(f"[{nome}] dias ausentes na origem: {len(faltam)} -> "
            + ", ".join(faltam.strftime("%Y-%m-%d")))
        if interp_max:
            da = da.interpolate_na("time", method="linear", max_gap=pd.Timedelta(days=interp_max + 1))
            log(f"[{nome}] falhas de ate {interp_max} dia(s) preenchidas por "
                "interpolacao linear no tempo")
    else:
        log(f"[{nome}] nenhum dia ausente na origem")
    da.attrs = {k: v for k, v in da.attrs.items() if k in ("units", "long_name")}
    return da.astype("float32")


def qc_basico(da, nome, vmin, vmax):
    v = da.values
    sempre_nan = np.isnan(v).all(axis=0)
    validas = ~sempre_nan
    falt = np.isnan(v[:, validas])
    log(f"[{nome}] {da.sizes['time']} dias ({str(da.time.values[0])[:10]} a "
        f"{str(da.time.values[-1])[:10]}), grade {da.sizes['lat']}x{da.sizes['lon']}")
    log(f"[{nome}] celulas com dado: {validas.sum()} de {validas.size} "
        f"({sempre_nan.sum()} sem dado: mascara terra/oceano do produto)")
    log(f"[{nome}] falhas dentro das celulas validas: {falt.sum()} valores "
        f"({100 * falt.mean():.4f}%); dias com alguma falha: {falt.any(axis=1).sum()}")
    log(f"[{nome}] minimo {np.nanmin(v):.2f}, maximo {np.nanmax(v):.2f}, "
        f"fora de [{vmin}, {vmax}]: {int(((v < vmin) | (v > vmax)).sum())}")
    return validas


def main():
    ci, cf = c.CLIM_INI, c.CLIM_FIM

    # ================================================================== TSM
    log("== TSM: NOAA OISST v2.1 ==")
    tsm = carregar("oisst", "sst", {"latitude": "lat", "longitude": "lon"})
    # limites do "global range test" do controle de qualidade do Argo para a
    # temperatura do mar: -2,5 a 40,0 C (Wong et al., 2025, Argo Quality Control
    # Manual for CTD and Trajectory Data, v3.9, p. 12, doi:10.13155/33951)
    oceano = qc_basico(tsm, "TSM", -2.5, 40.0)
    lat, lon, tempo = tsm.lat.values, tsm.lon.values, tsm.time.values
    doy = u.doy366(tempo)

    log(f"[TSM] climatologia diaria e p90, base {ci}-{cf} ...")
    clim, p90 = u.clim_diaria(tsm.values, tempo, ci, cf)
    anom = tsm.values - clim[doy - 1]

    # faixa costeira do Sudeste: oceano a ate COSTA_KM de terra entre COSTA_LAT
    terra_ref = (~oceano) & ((lat >= c.COSTA_LAT[0]) & (lat <= c.COSTA_LAT[1]))[:, None]
    costa = u.faixa_costeira(oceano, lat, lon, terra_ref, c.COSTA_KM)
    log(f"[TSM] faixa costeira (<= {c.COSTA_KM:.0f} km da costa, "
        f"{c.COSTA_LAT[0]} a {c.COSTA_LAT[1]}): {costa.sum()} celulas")

    # OCM ponto a ponto: a deteccao e repetida em cada celula do oceano, cada
    # uma comparada com a sua propria climatologia e o seu proprio p90
    log("[OCM] deteccao ponto a ponto (pode levar alguns minutos) ...")
    eventos, em_ocm = u.detectar_ocm_grade(tempo, tsm.values, clim, p90, oceano)

    dims = ("time", "lat", "lon")
    coords = dict(time=tempo, lat=lat, lon=lon)
    u.salvar(xr.Dataset(
        dict(tsm=(dims, tsm.values, {"units": "degC", "long_name": "TSM diaria OISST v2.1"}),
             anom=(dims, anom.astype("float32"),
                   {"units": "degC", "long_name": f"anomalia de TSM (base {ci}-{cf})"}),
             ocm=(dims, em_ocm.astype("int8"),
                  {"long_name": "dia em onda de calor marinha (1 = sim)"}),
             faixa_costeira=(("lat", "lon"), costa.astype("int8"))),
        coords, attrs=dict(fonte="NOAA OISST v2.1 (NOAA PSL, noaa.oisst.v2.highres)")),
        c.DIR_TRATADO / "tsm_diaria.nc")
    u.salvar(xr.Dataset(
        dict(clim=(("doy", "lat", "lon"), clim, {"units": "degC"}),
             p90=(("doy", "lat", "lon"), p90, {"units": "degC"})),
        dict(doy=np.arange(1, 367), lat=lat, lon=lon),
        attrs=dict(descricao=f"climatologia diaria e percentil 90, base {ci}-{cf}, "
                             "janela 11 dias (Hobday et al., 2016), media movel de 31 dias; "
                             "doy em calendario de 366 dias")),
        c.DIR_TRATADO / "tsm_climatologia.nc")

    # estatisticas de OCM por ano em cada celula (mapas anuais), com as regras
    # do codigo de referencia dos autores de Hobday et al. (2016), funcao
    # blockAverage: o evento conta no ano em que comeca; int_max = media dos
    # picos dos eventos do ano; int_max_max = maior pico do ano
    anos, anual = u.resumo_anual_ocm(eventos, em_ocm, tempo, oceano)
    unidades = dict(n_eventos="eventos/ano", dias_ocm="dias/ano", duracao_media="dias",
                    int_media="degC", int_max="degC", int_max_max="degC",
                    int_acumulada="degC dia")
    campos = {nome: (("ano", "lat", "lon"), campo, {"units": unidades[nome]})
              for nome, campo in anual.items()}
    campos["faixa_costeira"] = (("lat", "lon"), costa.astype("int8"))
    u.salvar(xr.Dataset(
        campos, dict(ano=anos, lat=lat, lon=lon),
        attrs=dict(descricao="estatisticas anuais de OCM por ponto de grade "
                             f"(Hobday et al., 2016; base {ci}-{cf}); regras da funcao "
                             "blockAverage do codigo dos autores (marineHeatWaves): "
                             "um evento conta no ano em que comeca; int_max = media "
                             "dos picos do ano; int_max_max = maior pico do ano")),
        c.DIR_TRATADO / "ocm_anual.nc")

    # resumo da faixa costeira: media das celulas da faixa, ano a ano ...
    resumo = pd.DataFrame(
        {nome: u.media_regional(campo, lat, costa) for nome, campo in anual.items()},
        index=pd.Index(anos, name="ano"))
    resumo.round(3).to_csv(c.DIR_TRATADO / "ocm_resumo_anual.csv")
    # ... e a media desses valores anuais em cada periodo de analise (cada ano
    # pesa igual: o valor descreve um "ano tipico" do periodo; anos sem evento
    # entram com 0 na frequencia e ficam de fora da media de duracao/intensidade)
    periodos = pd.DataFrame({f"{a}-{b}": resumo.loc[a:b].mean() for a, b in c.PERIODOS}).T
    periodos.round(3).to_csv(c.DIR_TRATADO / "ocm_resumo_periodos.csv", index_label="periodo")

    # lista dos eventos das celulas da faixa costeira
    ev = eventos[costa[eventos["i"], eventos["j"]]]
    ev = ev.assign(lat=lat[ev["i"]], lon=lon[ev["j"]])
    ev[["lat", "lon", "evento", "inicio", "fim", "pico", "duracao_dias",
        "int_max", "int_media", "int_acumulada"]].to_csv(
        c.DIR_TRATADO / "ocm_eventos.csv", index=False, date_format="%Y-%m-%d")
    log(f"[OCM] {len(eventos)} eventos em {int(oceano.sum())} celulas oceanicas; "
        f"{len(ev)} eventos nas {int(costa.sum())} celulas da faixa costeira")
    for nome, linha in periodos.iterrows():
        log(f"[OCM] faixa costeira, {nome}: {linha['n_eventos']:.2f} eventos/ano, "
            f"{linha['dias_ocm']:.1f} dias em OCM/ano, duracao media "
            f"{linha['duracao_media']:.1f} dias, intensidade media "
            f"{linha['int_media']:.2f} C, maxima (media dos picos) {linha['int_max']:.2f} C, "
            f"maior pico {linha['int_max_max']:.2f} C")

    # series diarias da faixa costeira: TSM media e fracao da area em OCM
    s_tsm = u.media_regional(tsm.values, lat, costa)
    s_clim, _ = u.clim_diaria(s_tsm, tempo, ci, cf)
    s_clim = s_clim[doy - 1]
    frac_ocm = u.media_regional(em_ocm, lat, costa)
    del tsm, anom, clim, p90, em_ocm

    # ========================================================= PRECIPITACAO
    log("\n== Precipitacao: CHIRPS v2.0 ==")
    pr = carregar("chirps", "prcp", {"T": "time", "Y": "lat", "X": "lon"}, interp_max=0)
    # o codigo de dado ausente dos arquivos (missing_value = -9999) ja vira NaN na
    # leitura; esta linha so garante que nenhum valor negativo passe (nao ha nenhum)
    pr = pr.where(pr >= 0)
    # limites: 0 (nao existe chuva negativa) e 1825 mm/dia, o recorde mundial de
    # chuva em 24 h (Foc-Foc, La Reuniao, 7-8/jan/1966; WMO, Records of Weather
    # and Climate Extremes, 2024, p. 1)
    qc_basico(pr, "PREC", 0.0, 1825.0)
    plat, plon = pr.lat.values, pr.lon.values

    arq_malha = c.DIR_BRUTO / "ibge_sudeste_uf.geojson"
    if not arq_malha.exists():
        r = requests.get(IBGE, timeout=120)
        r.raise_for_status()
        arq_malha.write_bytes(r.content)
    sudeste = u.mascara_geojson(arq_malha.read_text(encoding="utf-8"), plat, plon)
    sudeste &= np.isfinite(pr.values).any(axis=0)
    log(f"[PREC] mascara Regiao Sudeste (IBGE): {sudeste.sum()} celulas")

    pdims = ("time", "lat", "lon")
    u.salvar(xr.Dataset(
        dict(prec=(pdims, pr.values, {"units": "mm/dia", "long_name": "precipitacao diaria CHIRPS v2.0"}),
             sudeste=(("lat", "lon"), sudeste.astype("int8"))),
        dict(time=tempo, lat=plat, lon=plon),
        attrs=dict(fonte="CHIRPS v2.0 0.25 grau (IRI Data Library)")),
        c.DIR_TRATADO / "prec_diaria.nc")

    # mensal: acumulado, climatologia, anomalia
    mensal = pr.resample(time="MS").sum(skipna=False)
    base = mensal.sel(time=slice(f"{ci}-01-01", f"{cf}-12-31"))
    clim_m = base.groupby("time.month").mean("time")
    anom_m = mensal.groupby("time.month") - clim_m
    pct_m = 100 * (anom_m.groupby("time.month") / clim_m.where(clim_m > 1))
    u.salvar(xr.Dataset(
        dict(prec=mensal.assign_attrs(units="mm/mes"),
             anom=anom_m.drop_vars("month").assign_attrs(units="mm/mes"),
             anom_pct=pct_m.drop_vars("month").assign_attrs(units="%"),
             clim=clim_m.assign_attrs(units="mm/mes"),
             sudeste=(("lat", "lon"), sudeste.astype("int8"))),
        attrs=dict(descricao=f"acumulado mensal, climatologia {ci}-{cf} e anomalias")),
        c.DIR_TRATADO / "prec_mensal.nc")

    # serie diaria regional (media na Regiao Sudeste)
    s_pr = u.media_regional(pr.values, plat, sudeste)
    s_pclim, _ = u.clim_diaria(s_pr, tempo, ci, cf)
    s_pclim = s_pclim[doy - 1]

    # ======================================================= series regionais
    # frac_ocm: fracao (0 a 1) da area da faixa costeira em OCM em cada dia
    diaria = pd.DataFrame({
        "data": pd.DatetimeIndex(tempo).date,
        "tsm": s_tsm, "tsm_clim": s_clim,
        "tsm_anom": s_tsm - s_clim, "frac_ocm": frac_ocm,
        "prec": s_pr, "prec_clim": s_pclim, "prec_anom": s_pr - s_pclim,
    }).round(4)
    diaria.to_csv(c.DIR_TRATADO / "series_regionais_diarias.csv", index=False)

    d = diaria.assign(data=pd.to_datetime(diaria["data"])).set_index("data")
    m = pd.DataFrame({
        "tsm": d["tsm"].resample("MS").mean(),
        "tsm_anom": d["tsm_anom"].resample("MS").mean(),
        # soma das fracoes diarias = n. medio de dias em OCM por celula no mes
        "dias_ocm": d["frac_ocm"].resample("MS").sum(),
        "prec": d["prec"].resample("MS").sum(),
    })
    base_m = m.loc[f"{ci}":f"{cf}", "prec"]
    clim_pm = base_m.groupby(base_m.index.month).mean()
    m["prec_clim"] = clim_pm.reindex(m.index.month).values
    m["prec_anom"] = m["prec"] - m["prec_clim"]
    m["prec_anom_pct"] = 100 * m["prec_anom"] / m["prec_clim"]
    m.round(3).to_csv(c.DIR_TRATADO / "series_regionais_mensais.csv",
                      index_label="data")
    log("\n[series] series_regionais_diarias.csv e series_regionais_mensais.csv salvas")

    (c.DIR_TRATADO / "relatorio_qc.txt").write_text("\n".join(qc), encoding="utf-8")


if __name__ == "__main__":
    main()

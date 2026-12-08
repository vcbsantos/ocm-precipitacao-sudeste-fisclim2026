"""Teste de sensibilidade: os resultados mudam com a largura da faixa costeira?

A distancia de 200 km (COSTA_KM no config.py) e uma escolha do trabalho. Aqui as
metricas de OCM e a correlacao com a chuva sao refeitas com faixas de 50 a 300 km,
de duas formas:
  - inteira: todas as celulas ate a distancia escolhida (como no trabalho);
  - cortada: so as celulas entre as latitudes COSTA_LAT (25,5S a 18S).

A deteccao das OCM nao e refeita: ela e ponto a ponto, entao basta trocar as
celulas que entram na media. Nenhum arquivo do 02 ou do 04 e alterado.

Saidas:
  dados/tratados/sensibilidade_faixa_metricas.csv
  dados/tratados/sensibilidade_faixa_correlacao.csv

Uso:  python -X utf8 05_sensibilidade_faixa.py   (depois do 02 e do 04)
"""
import importlib

import numpy as np
import pandas as pd
from scipy import stats

import config as c
import util as u

s4 = importlib.import_module("04_ocm_chuva")   # mesmas funcoes do teste principal
LARGURAS = (50, 100, 150, 200, 250, 300)       # km


def correlacoes(dias, spi):
    """Spearman entre dias em OCM e SPI-1, com as mesmas regras do 04."""
    linhas = []
    for a, b in c.PERIODOS:
        for tend in s4.TENDENCIAS:
            ocm, chuva = dias.loc[f"{a}":f"{b}"], spi.loc[f"{a}":f"{b}"]
            if tend == "sem tendencia":
                ocm, chuva = s4.remover_tendencia(ocm), s4.remover_tendencia(chuva)
            r1, r2 = ocm.autocorr(1), chuva.autocorr(1)
            for k in s4.DEFASAGENS:
                par = pd.DataFrame({"ocm": ocm, "chuva": chuva.shift(-k)}).dropna()
                mes_chuva = (par.index.month - 1 + k) % 12 + 1
                for est, meses in s4.ESTACOES.items():
                    sel = par[np.isin(mes_chuva, meses)]
                    r = stats.spearmanr(sel["ocm"], sel["chuva"]).statistic
                    p = s4.valor_p(r, s4.n_efetivo(len(sel), r1, r2))
                    linhas.append(dict(periodo=f"{a}-{b}", tendencia=tend, estacao=est,
                                       defasagem=k, spearman=r, p_spearman=p))
    return pd.DataFrame(linhas)


def main():
    diario = u.abrir(c.DIR_TRATADO / "tsm_diaria.nc")
    anual = u.abrir(c.DIR_TRATADO / "ocm_anual.nc")
    lat, lon = diario.lat.values, diario.lon.values
    em_ocm = diario["ocm"].values
    oceano = np.isfinite(diario["tsm"].isel(time=0).values)
    metricas = [v for v in anual.data_vars if v != "faixa_costeira"]

    m = pd.read_csv(c.DIR_TRATADO / "series_regionais_mensais.csv",
                    parse_dates=["data"]).set_index("data")
    spi = s4.spi1(m["prec"], c.CLIM_INI, c.CLIM_FIM)

    entre_lat = ((lat >= c.COSTA_LAT[0]) & (lat <= c.COSTA_LAT[1]))[:, None]
    tab_metricas, tab_correl = [], []
    for km in LARGURAS:
        inteira = u.faixa_costeira(oceano, lat, lon, ~oceano & entre_lat, float(km))
        for tipo, faixa in (("inteira", inteira), ("cortada", inteira & entre_lat)):
            # metricas de OCM: media das celulas em cada ano, depois media dos anos
            por_ano = pd.DataFrame(
                {v: u.media_regional(anual[v].values, lat, faixa) for v in metricas},
                index=anual["ano"].values)
            for a, b in c.PERIODOS:
                tab_metricas.append(dict(largura_km=km, faixa=tipo, celulas=int(faixa.sum()),
                                         periodo=f"{a}-{b}", **por_ano.loc[a:b].mean()))
            # dias em OCM por mes e correlacao com a chuva (arredondado como no 02)
            frac = pd.Series(u.media_regional(em_ocm, lat, faixa),
                             index=pd.DatetimeIndex(diario.time.values)).round(4)
            dias = frac.resample("MS").sum().round(3)
            if km == c.COSTA_KM and tipo == "inteira":
                print("maior diferenca em relacao a serie do 02:",
                      (dias - m["dias_ocm"]).abs().max())
            r = correlacoes(dias, spi)
            r.insert(0, "largura_km", km)
            r.insert(1, "faixa", tipo)
            tab_correl.append(r)

    tab_metricas = pd.DataFrame(tab_metricas).round(3)
    tab_correl = pd.concat(tab_correl).round(4)
    tab_metricas.to_csv(c.DIR_TRATADO / "sensibilidade_faixa_metricas.csv", index=False)
    tab_correl.to_csv(c.DIR_TRATADO / "sensibilidade_faixa_correlacao.csv", index=False)

    # ---- resumo na tela
    print(tab_metricas.to_string(index=False))
    chuvosa = tab_correl[tab_correl["estacao"].str.startswith("chuvosa")]
    zero = chuvosa[chuvosa["defasagem"] == 0]
    print(f"\nEstacao chuvosa, sem defasagem: Spearman de {zero['spearman'].min()} a "
          f"{zero['spearman'].max()}; {(zero['p_spearman'] < 0.05).sum()} de {len(zero)} "
          "com p < 0,05. Sem significancia:")
    print(zero[zero["p_spearman"] >= 0.05].to_string(index=False))
    antes = chuvosa[chuvosa["defasagem"] > 0]
    print(f"\nEstacao chuvosa, OCM antes da chuva: {(antes['p_spearman'] < 0.05).sum()} "
          f"de {len(antes)} com p < 0,05")


if __name__ == "__main__":
    main()

"""Figuras de verificacao dos dados tratados (salvas em figuras/).

  fig1_area_de_estudo.png   - dominios, faixa costeira (TSM) e mascara Sudeste
  fig2_tsm_serie_ocm.png    - TSM costeira anual + dias de OCM por ano
  fig3_prec_climatologia.png- ciclo anual e anomalia anual da precipitacao
  fig4_campos_medios.png    - TSM media e precipitacao media anual
  fig5_ocm_mapas.png        - eventos e dias de OCM por ano, por ponto de grade,
                              em cada periodo de config.PERIODOS

Uso:  python -X utf8 03_figuras_verificacao.py
"""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import config as c
import util as u

plt.rcParams.update({"figure.dpi": 130, "font.size": 9, "axes.grid": True,
                     "grid.alpha": 0.3, "axes.spines.top": False,
                     "axes.spines.right": False})
AZUL, VERM, CINZA = "#2166ac", "#b2182b", "#555555"


def contornos(ax, **kw):
    gj = json.loads((c.DIR_BRUTO / "ibge_sudeste_uf.geojson").read_text(encoding="utf-8"))
    for feat in gj["features"]:
        g = feat["geometry"]
        polis = [g["coordinates"]] if g["type"] == "Polygon" else g["coordinates"]
        for poli in polis:
            xy = np.asarray(poli[0])
            ax.plot(xy[:, 0], xy[:, 1], **{"color": "k", "lw": 0.6, **kw})


def mapa(ax):
    ax.set_xlim(c.TSM_LON[0], c.TSM_LON[1])
    ax.set_ylim(c.TSM_LAT[0], c.TSM_LAT[1])
    ax.set_aspect(1 / np.cos(np.deg2rad(-22)))
    ax.set_xlabel("Longitude")
    ax.set_ylabel("Latitude")
    ax.grid(False)


def main():
    tsm = u.abrir(c.DIR_TRATADO / "tsm_diaria.nc")
    prm = u.abrir(c.DIR_TRATADO / "prec_mensal.nc")
    d = pd.read_csv(c.DIR_TRATADO / "series_regionais_diarias.csv", parse_dates=["data"]).set_index("data")
    m = pd.read_csv(c.DIR_TRATADO / "series_regionais_mensais.csv", parse_dates=["data"]).set_index("data")

    # ---- fig 1: area de estudo
    fig, ax = plt.subplots(figsize=(7, 5.6))
    oceano = np.isfinite(tsm.tsm.isel(time=0).values)
    ax.pcolormesh(tsm.lon, tsm.lat, np.where(oceano, 1.0, np.nan), cmap="Blues", vmin=0, vmax=4)
    ax.pcolormesh(tsm.lon, tsm.lat, np.where(tsm.faixa_costeira.values == 1, 1.0, np.nan),
                  cmap="Blues", vmin=0, vmax=1.4)
    ax.pcolormesh(prm.lon, prm.lat, np.where(prm.sudeste.values == 1, 1.0, np.nan),
                  cmap="Greens", vmin=0, vmax=2.2)
    contornos(ax)
    mapa(ax)
    ax.set_title("Área de estudo: faixa costeira para a TSM (azul-escuro, "
                 f"até {c.COSTA_KM:.0f} km da costa)\ne Região Sudeste para a precipitação (verde)")
    fig.savefig(c.DIR_FIG / "fig1_area_de_estudo.png", bbox_inches="tight")

    # ---- fig 2: TSM anual e dias de OCM
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(8, 5.6), sharex=True)
    anual = d["tsm"].resample("YS").mean()
    a1.plot(anual.index.year, anual.values, "-o", color=VERM, ms=3)
    a1.set_ylabel("TSM média anual (°C)")
    a1.set_title("TSM na faixa costeira do Sudeste (OISST v2.1)")
    resumo = pd.read_csv(c.DIR_TRATADO / "ocm_resumo_anual.csv", index_col="ano")
    a2.bar(resumo.index, resumo["dias_ocm"], color=VERM, width=0.8)
    a2.set_ylabel("Dias em OCM por ano")
    a2.set_xlabel("Ano")
    a2.set_title("Dias em onda de calor marinha, média das células da faixa costeira\n"
                 f"(detecção ponto a ponto; p90, ≥5 dias; base {c.CLIM_INI}–{c.CLIM_FIM})")
    fig.tight_layout()
    fig.savefig(c.DIR_FIG / "fig2_tsm_serie_ocm.png", bbox_inches="tight")

    # ---- fig 3: precipitacao
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.8))
    ciclo = m.groupby(m.index.month)["prec_clim"].first()
    a1.bar(ciclo.index, ciclo.values, color=AZUL)
    a1.set_xticks(range(1, 13), list("JFMAMJJASOND"))
    a1.set_ylabel("mm/mês")
    a1.set_title(f"Climatologia mensal da precipitação\nRegião Sudeste (CHIRPS, {c.CLIM_INI}–{c.CLIM_FIM})")
    an = m["prec_anom"].resample("YS").sum()
    a2.bar(an.index.year, an.values, color=np.where(an.values >= 0, AZUL, VERM), width=0.8)
    a2.axhline(0, color=CINZA, lw=0.8)
    a2.set_ylabel("mm/ano")
    a2.set_title("Anomalia anual da precipitação\nRegião Sudeste")
    fig.tight_layout()
    fig.savefig(c.DIR_FIG / "fig3_prec_climatologia.png", bbox_inches="tight")

    # ---- fig 4: campos medios
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.4))
    base = slice(f"{c.CLIM_INI}-01-01", f"{c.CLIM_FIM}-12-31")
    im = a1.pcolormesh(tsm.lon, tsm.lat, tsm.tsm.sel(time=base).mean("time"), cmap="RdYlBu_r")
    fig.colorbar(im, ax=a1, label="°C", shrink=0.85)
    a1.set_title(f"TSM média {c.CLIM_INI}–{c.CLIM_FIM}")
    pa = prm.clim.sum("month").where(prm.clim.notnull().all("month"))
    im = a2.pcolormesh(prm.lon, prm.lat, pa, cmap="YlGnBu")
    fig.colorbar(im, ax=a2, label="mm/ano", shrink=0.85)
    a2.set_title(f"Precipitação média anual {c.CLIM_INI}–{c.CLIM_FIM}")
    for ax in (a1, a2):
        contornos(ax)
        mapa(ax)
    fig.tight_layout()
    fig.savefig(c.DIR_FIG / "fig4_campos_medios.png", bbox_inches="tight")

    # ---- fig 5: mapas de OCM (ponto a ponto), um periodo por coluna
    ocm = u.abrir(c.DIR_TRATADO / "ocm_anual.nc")
    linhas = (("n_eventos", "Eventos de OCM por ano"), ("dias_ocm", "Dias em OCM por ano"))
    fig, eixos = plt.subplots(2, len(c.PERIODOS), figsize=(5.5 * len(c.PERIODOS), 8.4),
                              squeeze=False)
    for lin, (var, rotulo) in enumerate(linhas):
        medias = [ocm[var].sel(ano=slice(a, b)).mean("ano") for a, b in c.PERIODOS]
        vmax = max(float(x.max()) for x in medias)   # mesma escala nas colunas
        for col, ((a, b), campo) in enumerate(zip(c.PERIODOS, medias)):
            ax = eixos[lin, col]
            im = ax.pcolormesh(ocm.lon, ocm.lat, campo, cmap="YlOrRd", vmin=0, vmax=vmax)
            ax.contour(ocm.lon, ocm.lat, ocm.faixa_costeira, levels=[0.5],
                       colors=AZUL, linewidths=0.8)
            fig.colorbar(im, ax=ax, shrink=0.85)
            ax.set_title(f"{rotulo}, {a}–{b}")
            contornos(ax)
            mapa(ax)
    fig.suptitle("OCM por ponto de grade (contorno azul: faixa costeira)")
    fig.tight_layout()
    fig.savefig(c.DIR_FIG / "fig5_ocm_mapas.png", bbox_inches="tight")
    print("Figuras salvas em", c.DIR_FIG)


if __name__ == "__main__":
    main()

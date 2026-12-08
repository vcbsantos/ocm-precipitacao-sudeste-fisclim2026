"""Relacao entre as OCM da faixa costeira e a precipitacao no Sudeste (secao 2.5).

Plano aprovado pelo grupo em 17/11/2026:
  - escala mensal (dados/tratados/series_regionais_mensais.csv);
  - OCM: dias_ocm = numero medio de dias em OCM por celula da faixa costeira no mes;
  - chuva: SPI de 1 mes (SPI-1; McKee et al., 1993), indice recomendado pela
    OMM (WMO, 2012, WMO-No. 1090), com a distribuicao gama ajustada no
    periodo-base (CLIM_INI-CLIM_FIM); como teste de sensibilidade, o Spearman
    sem defasagem tambem e calculado com a anomalia em mm, em % e padronizada;
  - duas estacoes, definidas pelo mes da CHUVA: chuvosa (out-mar) e seca (abr-set);
  - Spearman (principal) e Pearson (complemento);
  - defasagens de -3 a +3 meses: defasagem k compara a OCM do mes t com a chuva
    do mes t+k (k > 0: OCM antes da chuva; k < 0: chuva antes da OCM);
  - com e sem a tendencia linear das duas series;
  - significancia: teste t com tamanho de amostra efetivo (Bretherton et al., 1999);
  - compostos: chuva nos meses do tercil superior x tercil inferior de dias_ocm
    (teste de Mann-Whitney), sem defasagem;
  - periodos de config.PERIODOS.

Saidas:
  dados/tratados/correlacao_ocm_chuva.csv
  dados/tratados/compostos_ocm_chuva.csv
  dados/tratados/sensibilidade_variavel_chuva.csv
  figuras/fig6_correlacao_defasagem.png

Uso:  python -X utf8 04_ocm_chuva.py
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

import config as c

DEFASAGENS = range(-3, 4)
ESTACOES = {"chuvosa (out-mar)": [10, 11, 12, 1, 2, 3],
            "seca (abr-set)": [4, 5, 6, 7, 8, 9]}
TENDENCIAS = ("com tendencia", "sem tendencia")


def spi1(prec, ini, fim):
    """SPI de 1 mes (WMO, 2012, p. 4): para cada mes do ano, ajusta uma
    distribuicao gama aos totais mensais do periodo-base e converte a
    probabilidade acumulada de cada total para a normal padrao.
    SPI = 0 e a mediana; -1 e +1 ficam a um desvio-padrao dela."""
    base = prec.loc[f"{ini}":f"{fim}"]
    if (base <= 0).any():
        raise ValueError("ha meses com chuva zero no periodo-base: o SPI exigiria "
                         "a versao com probabilidade de zero (gama mista)")
    spi = pd.Series(np.nan, index=prec.index)
    for mes in range(1, 13):
        forma, _, escala = stats.gamma.fit(base[base.index.month == mes], floc=0)
        sel = prec.index.month == mes
        spi[sel] = stats.norm.ppf(stats.gamma.cdf(prec[sel], forma, scale=escala))
    return spi


def remover_tendencia(s):
    """Subtrai da serie a reta ajustada por minimos quadrados."""
    x = np.arange(len(s))
    inclinacao, intercepto = np.polyfit(x, s.values, 1)
    return s - (inclinacao * x + intercepto)


def n_efetivo(n, r1, r2):
    """Tamanho de amostra efetivo de Bretherton et al. (1999): desconta a
    persistencia das series (r1, r2 = autocorrelacoes de um mes)."""
    return min(n, n * (1 - r1 * r2) / (1 + r1 * r2))


def valor_p(r, n_ef):
    """Teste t bilateral para r = 0, com n_ef - 2 graus de liberdade."""
    t = r * np.sqrt((n_ef - 2) / (1 - r ** 2))
    return 2 * stats.t.sf(abs(t), n_ef - 2)


def main():
    ci, cf = c.CLIM_INI, c.CLIM_FIM
    m = pd.read_csv(c.DIR_TRATADO / "series_regionais_mensais.csv",
                    parse_dates=["data"]).set_index("data")

    # variavel principal da chuva: SPI-1
    m["spi1"] = spi1(m["prec"], ci, cf)
    # so para o teste de sensibilidade: anomalia padronizada (anomalia em mm
    # dividida pelo desvio-padrao do mesmo mes do ano no periodo-base)
    base = m.loc[f"{ci}":f"{cf}", "prec"]
    desvio = base.groupby(base.index.month).std()
    m["prec_z"] = m["prec_anom"] / desvio.reindex(m.index.month).values

    correl, compostos = [], []
    for a, b in c.PERIODOS:
        p = m.loc[f"{a}":f"{b}"]
        for tend in TENDENCIAS:
            ocm, chuva = p["dias_ocm"], p["spi1"]
            if tend == "sem tendencia":
                ocm, chuva = remover_tendencia(ocm), remover_tendencia(chuva)
            r1, r2 = ocm.autocorr(1), chuva.autocorr(1)

            for k in DEFASAGENS:
                # chuva.shift(-k) poe na linha do mes t a chuva do mes t+k
                par = pd.DataFrame({"ocm": ocm, "chuva": chuva.shift(-k)}).dropna()
                mes_chuva = (par.index.month - 1 + k) % 12 + 1
                for est, meses in ESTACOES.items():
                    sel = par[np.isin(mes_chuva, meses)]
                    n_ef = n_efetivo(len(sel), r1, r2)
                    rs = stats.spearmanr(sel["ocm"], sel["chuva"]).statistic
                    rp = stats.pearsonr(sel["ocm"], sel["chuva"]).statistic
                    correl.append(dict(
                        periodo=f"{a}-{b}", tendencia=tend, estacao=est, defasagem=k,
                        n=len(sel), n_efetivo=n_ef,
                        spearman=rs, p_spearman=valor_p(rs, n_ef),
                        pearson=rp, p_pearson=valor_p(rp, n_ef)))

            # compostos (sem defasagem): chuva com muita x pouca OCM
            for est, meses in ESTACOES.items():
                sel = pd.DataFrame({"ocm": ocm, "chuva": chuva})[np.isin(ocm.index.month, meses)]
                q1, q2 = sel["ocm"].quantile([1 / 3, 2 / 3])
                muita = sel.loc[sel["ocm"] >= q2, "chuva"]
                pouca = sel.loc[sel["ocm"] <= q1, "chuva"]
                compostos.append(dict(
                    periodo=f"{a}-{b}", tendencia=tend, estacao=est,
                    n_muita_ocm=len(muita), n_pouca_ocm=len(pouca),
                    mediana_chuva_muita_ocm=muita.median(),
                    mediana_chuva_pouca_ocm=pouca.median(),
                    diferenca=muita.median() - pouca.median(),
                    p_mann_whitney=stats.mannwhitneyu(muita, pouca).pvalue))

    # sensibilidade: o Spearman sem defasagem muda com a variavel de chuva?
    variaveis = {"anomalia_mm": "prec_anom", "anomalia_pct": "prec_anom_pct",
                 "padronizada": "prec_z", "spi1": "spi1"}
    sensib = []
    for a, b in c.PERIODOS:
        p = m.loc[f"{a}":f"{b}"]
        for tend in TENDENCIAS:
            for est, meses in ESTACOES.items():
                linha = dict(periodo=f"{a}-{b}", tendencia=tend, estacao=est)
                sel = np.isin(p.index.month, meses)
                for nome, coluna in variaveis.items():
                    ocm, chuva = p["dias_ocm"], p[coluna]
                    if tend == "sem tendencia":
                        ocm, chuva = remover_tendencia(ocm), remover_tendencia(chuva)
                    linha[nome] = stats.spearmanr(ocm[sel], chuva[sel]).statistic
                sensib.append(linha)

    correl = pd.DataFrame(correl)
    compostos = pd.DataFrame(compostos)
    sensib = pd.DataFrame(sensib)
    correl.round(4).to_csv(c.DIR_TRATADO / "correlacao_ocm_chuva.csv", index=False)
    compostos.round(4).to_csv(c.DIR_TRATADO / "compostos_ocm_chuva.csv", index=False)
    sensib.round(4).to_csv(c.DIR_TRATADO / "sensibilidade_variavel_chuva.csv", index=False)

    # ---- resumo na tela: Spearman por defasagem (* = p < 0,05)
    pd.set_option("display.width", 140)
    marca = correl["spearman"].round(2).astype(str) + np.where(correl["p_spearman"] < 0.05, "*", " ")
    tabela = correl.assign(r=marca).pivot_table(
        index=["periodo", "tendencia", "estacao"], columns="defasagem", values="r", aggfunc="first")
    print("Spearman entre dias_ocm e o SPI-1 da chuva (* = p < 0,05 com n efetivo)")
    print("defasagem > 0: OCM antes da chuva; < 0: chuva antes da OCM\n")
    print(tabela.to_string())
    print("\nCompostos (sem defasagem): mediana do SPI-1")
    print(compostos.round(3).to_string(index=False))
    print("\nSensibilidade: Spearman sem defasagem com cada variavel de chuva")
    print(sensib.round(3).to_string(index=False))

    # ---- figura: Spearman x defasagem, um painel por periodo e estacao
    fig, eixos = plt.subplots(len(c.PERIODOS), len(ESTACOES), figsize=(9, 6.5),
                              sharex=True, sharey=True, squeeze=False)
    cores = {"com tendencia": "#b2182b", "sem tendencia": "#2166ac"}
    for lin, (a, b) in enumerate(c.PERIODOS):
        for col, est in enumerate(ESTACOES):
            ax = eixos[lin, col]
            for tend in TENDENCIAS:
                s = correl[(correl["periodo"] == f"{a}-{b}") & (correl["estacao"] == est)
                           & (correl["tendencia"] == tend)]
                sig = s["p_spearman"] < 0.05
                ax.plot(s["defasagem"], s["spearman"], "-", color=cores[tend], lw=1.2, label=tend)
                ax.plot(s["defasagem"][sig], s["spearman"][sig], "o", color=cores[tend], ms=6)
                ax.plot(s["defasagem"][~sig], s["spearman"][~sig], "o", mfc="white",
                        color=cores[tend], ms=6)
            ax.axhline(0, color="k", lw=0.8)
            ax.set_title(f"{a}–{b}, estação {est}", fontsize=9)
            ax.grid(alpha=0.3)
            if lin == len(c.PERIODOS) - 1:
                ax.set_xlabel("defasagem (meses)  ← chuva antes | OCM antes →")
            if col == 0:
                ax.set_ylabel("Spearman")
    eixos[0, 0].legend(fontsize=8)
    fig.suptitle("Correlação entre dias em OCM (faixa costeira) e SPI-1 da chuva (Sudeste)\n"
                 "círculo cheio: p < 0,05 (teste t com tamanho de amostra efetivo)", fontsize=10)
    fig.tight_layout()
    fig.savefig(c.DIR_FIG / "fig6_correlacao_defasagem.png")
    print("\nSalvos: correlacao_ocm_chuva.csv, compostos_ocm_chuva.csv, "
          "sensibilidade_variavel_chuva.csv, fig6_correlacao_defasagem.png")


if __name__ == "__main__":
    main()

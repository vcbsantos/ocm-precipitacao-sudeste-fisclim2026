"""As OCM da faixa costeira aumentaram entre 1982 e 2025? (secoes 2.5 e 3.2)

Aplica o teste de Mann-Kendall (Helsel et al., 2020, p. 332) a cada metrica anual
de OCM e a TSM media anual da faixa costeira. O teste verifica se os valores
tendem a aumentar (tau > 0) ou a diminuir (tau < 0) com o passar dos anos.

O teste supoe que a serie, sem a tendencia, nao tenha autocorrelacao. Por isso a
tabela traz tambem a autocorrelacao de um ano para o outro, sem a tendencia.

O teste e feito em dois periodos: 1982-2025 (serie completa) e 1982-2015, porque
a versao 2.1 do OISST mudou o processamento a partir de janeiro de 2016 (Huang et
al., 2021, p. 2937). Se o aumento ja aparece ate 2015, ele nao vem dessa mudanca.

Saida:  dados/tratados/tendencia_ocm.csv
Uso:    python -X utf8 06_tendencia_ocm.py   (depois do 02)
"""
import importlib

import pandas as pd
from scipy import stats

import config as c

s4 = importlib.import_module("04_ocm_chuva")   # usa a funcao remover_tendencia
PERIODOS = [(1982, 2025), (1982, 2015)]


def main():
    anual = pd.read_csv(c.DIR_TRATADO / "ocm_resumo_anual.csv", index_col="ano")
    diaria = pd.read_csv(c.DIR_TRATADO / "series_regionais_diarias.csv",
                         parse_dates=["data"], index_col="data")
    anual["tsm"] = diaria["tsm"].groupby(diaria.index.year).mean()

    linhas = []
    for a, b in PERIODOS:
        for nome in anual.columns:
            serie = anual.loc[a:b, nome].dropna()
            # Mann-Kendall = correlacao de Kendall entre a variavel e o tempo
            teste = stats.kendalltau(serie.index, serie)
            linhas.append(dict(periodo=f"{a}-{b}", variavel=nome, n_anos=len(serie),
                               tau=teste.statistic, p_mann_kendall=teste.pvalue,
                               autocorrelacao=s4.remover_tendencia(serie).autocorr(1)))
    tabela = pd.DataFrame(linhas).round(4)
    tabela.to_csv(c.DIR_TRATADO / "tendencia_ocm.csv", index=False)
    print(tabela.to_string(index=False))


if __name__ == "__main__":
    main()

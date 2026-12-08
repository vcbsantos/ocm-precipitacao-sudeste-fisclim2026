"""Configuracao comum do pipeline OCM x precipitacao (Sudeste do Brasil).

Altere aqui a area, o periodo e a climatologia; os demais scripts leem daqui.
"""
from pathlib import Path

RAIZ = Path(__file__).resolve().parent.parent
DIR_BRUTO = RAIZ / "dados" / "brutos"
DIR_TRATADO = RAIZ / "dados" / "tratados"
DIR_FIG = RAIZ / "figuras"

# Periodo de analise (anos completos, comuns as duas bases)
ANO_INI, ANO_FIM = 1982, 2025

# Periodo-base da climatologia (normal climatologica OMM 1991-2020)
CLIM_INI, CLIM_FIM = 1991, 2020

# Periodos para os quais as estatisticas de OCM sao resumidas (decisao do
# grupo: analisar a serie completa e tambem so o periodo-base)
PERIODOS = [(1982, 2025), (1991, 2020)]

# TSM: oceano adjacente ao Sudeste (Atlantico Sudoeste)
TSM_LAT = (-30.0, -14.0)
TSM_LON = (-54.0, -34.0)

# Precipitacao: continente (SP, RJ, MG, ES)
PREC_LAT = (-26.0, -14.0)
PREC_LON = (-54.0, -38.0)

# Faixa costeira usada na serie regional de TSM (celulas oceanicas ate
# COSTA_KM da costa do Sudeste, entre as latitudes abaixo)
COSTA_KM = 200.0
COSTA_LAT = (-25.5, -18.0)

for d in (DIR_BRUTO / "oisst", DIR_BRUTO / "chirps", DIR_TRATADO, DIR_FIG):
    d.mkdir(parents=True, exist_ok=True)

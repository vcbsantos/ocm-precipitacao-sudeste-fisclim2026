# Dados do trabalho — OCM × precipitação no Sudeste

Obtenção e tratamento de TSM (NOAA OISST v2.1) e precipitação (CHIRPS v2.0), 1982–2025.

Os arquivos `.nc` da tabela são gerados pelo script 02 e não estão no repositório, por causa do tamanho. Para rodar os scripts, veja o [README](../README.md).

## O que há em `dados/tratados/`

| Arquivo | Conteúdo |
|---|---|
| `tsm_diaria.nc` | `tsm` e `anom` diárias (tempo, lat, lon), em °C; `ocm` (1 nos dias em OCM, por ponto de grade); `faixa_costeira` (máscara 0/1) |
| `tsm_climatologia.nc` | `clim` (média) e `p90` (percentil 90) por dia do ano (366) e ponto de grade |
| `prec_diaria.nc` | `prec` diária em mm/dia; `sudeste` (máscara 0/1 da Região Sudeste) |
| `prec_mensal.nc` | `prec` (acumulado mensal), `clim` (climatologia por mês), `anom` (mm) e `anom_pct` (%) |
| `ocm_anual.nc` | Estatísticas de OCM por ano e por ponto de grade (ano, lat, lon): `n_eventos`, `dias_ocm`, `duracao_media`, `int_media`, `int_max` (média dos picos), `int_max_max` (maior pico), `int_acumulada` |
| `ocm_resumo_anual.csv` | As mesmas estatísticas, ano a ano, na média das células da faixa costeira |
| `ocm_resumo_periodos.csv` | Média dos valores anuais em cada período de análise (1982–2025 e 1991–2020) |
| `ocm_eventos.csv` | Lista dos eventos de OCM de cada célula da faixa costeira: lat, lon, início, fim, pico, duração e intensidades |
| `series_regionais_diarias.csv` | Séries médias: TSM da faixa costeira e precipitação do Sudeste, com climatologia e anomalia; `frac_ocm` é a fração (0 a 1) da área da faixa costeira em OCM no dia |
| `series_regionais_mensais.csv` | As mesmas séries em escala mensal; `dias_ocm` é o nº médio de dias em OCM por célula da faixa costeira no mês |
| `relatorio_qc.txt` | Resultado do controle de qualidade |
| `correlacao_ocm_chuva.csv` | Gerado pelo 04. Spearman e Pearson entre `dias_ocm` e o SPI-1 da chuva do Sudeste, por período, estação (chuvosa out–mar, seca abr–set, pelo mês da chuva), defasagem (−3 a +3 meses; positiva = OCM antes da chuva) e com/sem tendência linear; `n_efetivo` e valores p pelo teste t com tamanho de amostra efetivo |
| `compostos_ocm_chuva.csv` | Gerado pelo 04. Mediana do SPI-1 nos meses do tercil superior e do tercil inferior de `dias_ocm`, sem defasagem, com teste de Mann-Whitney |
| `sensibilidade_variavel_chuva.csv` | Gerado pelo 04. Spearman sem defasagem entre `dias_ocm` e quatro variáveis de chuva (anomalia em mm, em %, padronizada e SPI-1), para mostrar que o resultado não depende dessa escolha |
| `sensibilidade_faixa_metricas.csv` e `sensibilidade_faixa_correlacao.csv` | Teste do 05: métricas de OCM e Spearman com o SPI-1 para faixas costeiras de 50 a 300 km, inteiras e cortadas nas latitudes de 25,5°S e 18°S |
| `tendencia_ocm.csv` | Gerado pelo 06. Teste de Mann-Kendall (`tau` e valor p) para cada métrica anual de OCM e para a TSM média anual da faixa costeira, em 1982–2025 e em 1982–2015 (antes da mudança no processamento do OISST v2.1, em janeiro de 2016); `autocorrelacao` é a de um ano para o outro, sem a tendência linear |

O SPI-1 (usado só no 04) é o índice de precipitação padronizado de 1 mês recomendado pela OMM (WMO-No. 1090). Para cada mês do ano, ajusta-se uma distribuição gama aos totais de 1991–2020 e converte-se a probabilidade de cada total para a normal padrão. A anomalia padronizada (só para a sensibilidade) é a anomalia em mm dividida pelo desvio-padrão daquele mês do ano em 1991–2020.

## Escolhas feitas (todas alteráveis em `config.py`)

- **Período:** 1982–2025, o intervalo de anos completos comum às duas bases.
- **Climatologia:** 1991–2020 (normal da OMM), a mesma para TSM e precipitação.
- **TSM:** climatologia diária e p90 calculados com todos os dias dentro de uma janela de 11 dias, em 30 anos de base, como em Hobday et al. (2016). O resultado é suavizado com média móvel de 31 dias: o artigo recomenda "janela móvel de 30 dias", e usou-se 31 para a média ficar centrada no dia, como no código de referência dos autores.
- **Faixa costeira:** células oceânicas a até 200 km da costa entre 25,5°S e 18°S. A distância de 200 km é uma escolha deste trabalho, testada no script 05. O OISST tem células de ~25 km, então a faixa de 10–20 km do trabalho anterior não é resolvida por essa base.
- **Precipitação regional:** média ponderada pela área das células dentro da Região Sudeste (malha do IBGE).
- **OCM:** TSM acima do p90 por 5 dias ou mais, unindo eventos separados por até 2 dias, como em Hobday et al. (2016), o artigo indicado pelo professor. A detecção é feita ponto a ponto: cada célula do oceano é comparada com a sua própria climatologia e o seu próprio p90 (decisão do grupo em 16/11/2026).
- **Métricas de OCM:** frequência (eventos por ano e dias em OCM por ano), duração e intensidade (média, máxima e acumulada, relativas à média climatológica). O resumo anual segue as regras da função `blockAverage` do código de referência dos autores de Hobday et al. (2016) ([marineHeatWaves](https://github.com/ecjoliver/marineHeatWaves)), com blocos de 1 ano. Por isso, um evento conta no ano em que começa, e os dias em OCM contam no ano do calendário em que caem. Em `int_max` fica a média dos picos dos eventos do ano (`intensity_max` dos autores), e em `int_max_max` o maior pico do ano (`intensity_max_max`). Os valores da faixa costeira são a média, ponderada pela área, das células da faixa. Os valores de cada período são a média dos valores anuais, com cada ano pesando igual. Essas três escolhas foram aprovadas pelo grupo em 17/11/2026.
- **Períodos de análise:** 1982–2025 (série completa) e 1991–2020 (período-base), definidos em `PERIODOS` no `config.py`. A climatologia e o p90 são sempre os de 1991–2020.

## Observações

- No Windows, a biblioteca `netCDF4` não abre arquivos em pastas com acento (como "Física"). Para ler os arquivos tratados use `xarray.open_dataset(caminho, engine="h5netcdf")`, ou a função `abrir()` de `scripts/util.py`.
- A TSM vem do NOAA PSL, que só oferece o arquivo global de cada ano (~480 MB). O script baixa um ano por vez, recorta a área e apaga o arquivo global; em disco ficam só os recortes (~2 MB por ano), mas o tráfego total é de cerca de 21 GB.
- A primeira tentativa usou o ERDDAP do NOAA CoastWatch, que recorta no servidor. Foi descartada: a série de lá tinha dias ausentes em vários anos (1992–1994, 2011, 2021–2025) e pequenas diferenças de valor em relação ao PSL.
- O CHIRPS só tem dados sobre o continente.

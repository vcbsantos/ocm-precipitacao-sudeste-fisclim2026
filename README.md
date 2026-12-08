# Ondas de calor marinhas e precipitação no Sudeste do Brasil

Códigos, resultados e explicações do trabalho "Análise de eventos de ondas de calor marinhas e suas possíveis influências no regime de precipitação da região sudeste do Brasil", da disciplina Física do Clima (PPGM/UFRJ, 2026).

O trabalho detecta as ondas de calor marinhas (OCM) na faixa costeira do Sudeste entre 1982 e 2025 e testa se elas estão associadas à precipitação na Região Sudeste.

## O que há em cada pasta

| Pasta | Conteúdo |
|---|---|
| [scripts/](scripts/) | Códigos em Python, numerados na ordem em que rodam |
| [explicacoes/](explicacoes/) | Explicação passo a passo dos scripts 02 e 04, em PDF |
| [dados/](dados/) | Tabelas de resultados e a descrição de cada arquivo |
| [figuras/](figuras/) | Figuras geradas pelos scripts 03 e 04 |

## O que cada script faz

| Script | O que faz |
|---|---|
| `01_baixar_dados.py` | Baixa a temperatura da superfície do mar (TSM) e a precipitação, um arquivo por ano |
| `02_tratar_dados.py` | Confere os dados, calcula climatologias e anomalias, detecta as OCM e gera as séries regionais ([explicação](explicacoes/Explicacao_02_tratar_dados.pdf)) |
| `03_figuras_verificacao.py` | Faz as figuras 1 a 5, usadas para conferir o tratamento |
| `04_ocm_chuva.py` | Testa a relação entre as OCM e a precipitação, com correlações e compostos ([explicação](explicacoes/Explicacao_04_ocm_chuva.pdf)) |
| `05_sensibilidade_faixa.py` | Refaz os cálculos com faixas costeiras de 50 a 300 km, para ver se o resultado muda |
| `06_tendencia_ocm.py` | Testa se as OCM e a TSM aumentaram entre 1982 e 2025 (teste de Mann-Kendall) |
| `config.py` | Guarda a área, o período e o período-base da climatologia |
| `util.py` | Guarda as funções usadas por mais de um script, como a detecção das OCM |

## Dados

| Variável | Base | Resolução | Fonte |
|---|---|---|---|
| TSM | NOAA OISST v2.1 | diária, 0,25° | [NOAA PSL](https://psl.noaa.gov/data/gridded/data.noaa.oisst.v2.highres.html) |
| Precipitação | CHIRPS v2.0 | diária, 0,25° | [IRI Data Library](https://iridl.ldeo.columbia.edu/SOURCES/.UCSB/.CHIRPS/.v2p0/.daily-improved/.global/.0p25/) |
| Limites dos estados | Malha do IBGE | – | [API de malhas do IBGE](https://servicodados.ibge.gov.br/api/v3/malhas/regioes/3?formato=application/vnd.geo%2Bjson&qualidade=intermediaria&intrarregiao=UF) |

Os dados brutos e os arquivos NetCDF não estão aqui por causa do tamanho.

## Método, em resumo

- **OCM:** definição de Hobday et al. (2016). Em cada ponto de grade, a TSM fica acima do percentil 90 por pelo menos 5 dias seguidos, e eventos separados por até 2 dias são unidos. A climatologia é a de 1991–2020.
- **Faixa costeira:** pontos de oceano a até 200 km da costa, tomando como referência o litoral entre 25,5°S e 18°S.
- **Precipitação:** média da Região Sudeste, expressa pelo índice de precipitação padronizado de 1 mês (SPI-1).
- **Testes:** correlações de Spearman e de Pearson por estação, com defasagens de −3 a +3 meses, com e sem tendência. O aumento das OCM é avaliado pelo teste de Mann-Kendall.

## Como rodar

É preciso ter o Python instalado (o trabalho usou a versão 3.14.2). Na pasta do projeto:

```
pip install -r requirements.txt
cd scripts
python -X utf8 04_ocm_chuva.py
```

O script 04 roda direto, porque a tabela que ele usa (`dados/tratados/series_regionais_mensais.csv`) já está aqui.

Para refazer tudo desde o início, rode os scripts na ordem, de 01 a 06. Há dois cuidados:

- O download da TSM soma cerca de 21 GB de tráfego. O script guarda só o recorte da área de estudo.
- As páginas da IRI Data Library pedem login no navegador, mas o download pelo script 01 funciona sem login (testado em 08/12/2026). Se parar de funcionar, os mesmos dados estão no [site do produtor do CHIRPS](https://data.chc.ucsb.edu/products/CHIRPS/v2.0/global_daily/netcdf/p25/).

## Uso de inteligência artificial

Os códigos, as explicações em PDF e os textos deste repositório foram criados com o Claude (Claude Code), assistente de inteligência artificial da Anthropic. Os autores do trabalho definiram o tema, aprovaram as principais escolhas do método e são responsáveis pelo conteúdo.

## Referências principais

- FUNK, C. et al. The climate hazards infrared precipitation with stations: a new environmental record for monitoring extremes. *Scientific Data*, v. 2, 150066, 2015. https://doi.org/10.1038/sdata.2015.66
- HOBDAY, A. J. et al. A hierarchical approach to defining marine heatwaves. *Progress in Oceanography*, v. 141, p. 227–238, 2016. https://doi.org/10.1016/j.pocean.2015.12.014
- HUANG, B. et al. Improvements of the daily optimum interpolation sea surface temperature (DOISST) version 2.1. *Journal of Climate*, v. 34, n. 8, p. 2923–2939, 2021. https://doi.org/10.1175/JCLI-D-20-0166.1
- OLIVER, E. C. J. marineHeatWaves: código em Python dos autores do método. https://github.com/ecjoliver/marineHeatWaves

"""Baixa os recortes regionais de TSM (NOAA OISST v2.1) e precipitacao (CHIRPS v2.0).

Gera um arquivo NetCDF por ano em dados/brutos/. Arquivos ja existentes sao
pulados, entao o script pode ser interrompido e rodado de novo.

  TSM  : NOAA OISST v2.1 (AVHRR), diaria, 0,25 grau - NOAA PSL
         https://downloads.psl.noaa.gov/Datasets/noaa.oisst.v2.highres/
         O PSL so oferece o arquivo global de cada ano (~480 MB). O script baixa
         o arquivo global para um arquivo temporario, recorta a area de estudo,
         salva o recorte (~2 MB) e apaga o arquivo global.
  Prec.: CHIRPS v2.0, diaria, 0,25 grau - IRI Data Library (recorte no servidor)
         SOURCES .UCSB .CHIRPS .v2p0 .daily-improved .global .0p25 .prcp

Uso:  python -X utf8 01_baixar_dados.py
"""
import sys
import time

import pandas as pd
import requests
import xarray as xr

import config as c
import util as u

PSL = "https://downloads.psl.noaa.gov/Datasets/noaa.oisst.v2.highres/sst.day.mean.{ano}.nc"
IRI = ("https://iridl.ldeo.columbia.edu/SOURCES/.UCSB/.CHIRPS/.v2p0/"
       ".daily-improved/.global/.0p25/.prcp")


def url_chirps(ano):
    (la0, la1), (lo0, lo1) = c.PREC_LAT, c.PREC_LON
    return (f"{IRI}/X/({lo0})/({lo1})/RANGEEDGES/Y/({la0})/({la1})/RANGEEDGES/"
            f"T/(1%20Jan%20{ano})/(31%20Dec%20{ano})/RANGEEDGES/data.nc")


def _download(url, arquivo):
    with requests.get(url, stream=True, timeout=(30, 600)) as r:
        r.raise_for_status()
        total = int(r.headers.get("Content-Length", 0))
        with open(arquivo, "wb") as f:
            for bloco in r.iter_content(1 << 22):
                f.write(bloco)
    if total and arquivo.stat().st_size != total:
        raise IOError(f"download truncado ({arquivo.stat().st_size} de {total} bytes)")


def _dias_no_ano(ano):
    return 366 if pd.Timestamp(year=ano, month=1, day=1).is_leap_year else 365


def obter_oisst(ano, destino):
    """Baixa o arquivo global do PSL, recorta TSM_LAT/TSM_LON e salva."""
    tmp = c.DIR_BRUTO / "oisst" / f"_global_{ano}.tmp"
    try:
        _download(PSL.format(ano=ano), tmp)
        with xr.open_dataset(tmp, engine="h5netcdf") as ds:
            (la0, la1), (lo0, lo1) = c.TSM_LAT, c.TSM_LON
            sst = ds["sst"].sel(lat=slice(la0, la1 + 0.2),
                                lon=slice(lo0 % 360, lo1 % 360 + 0.2)).load()
        sst = sst.assign_coords(lon=((sst.lon + 180) % 360) - 180,
                                time=sst.indexes["time"].normalize())
        n = sst.sizes["time"]
        if n != _dias_no_ano(ano):
            raise ValueError(f"ano incompleto ({n} dias)")
        sst.attrs = {"units": "degC", "long_name": "Daily Sea Surface Temperature"}
        u.salvar(sst.astype("float32").to_dataset(name="sst").assign_attrs(
            fonte="NOAA OISST v2.1 (NOAA PSL, noaa.oisst.v2.highres)"), destino,
            silencioso=True)
        return n
    finally:
        tmp.unlink(missing_ok=True)


def obter_chirps(ano, destino):
    tmp = destino.with_suffix(".parcial")
    try:
        _download(url_chirps(ano), tmp)
        with u.abrir(tmp, decode_times=False) as ds:
            n = ds.sizes["T"]
        if n != _dias_no_ano(ano):
            raise ValueError(f"ano incompleto ({n} dias)")
        tmp.replace(destino)
        return n
    finally:
        tmp.unlink(missing_ok=True)


def tentar(func, ano, destino, tentativas=4):
    if destino.exists() and destino.stat().st_size > 0:
        return "ja existe"
    for i in range(1, tentativas + 1):
        try:
            n = func(ano, destino)
            return f"ok ({destino.stat().st_size / 1e6:.1f} MB, {n} dias)"
        except Exception as e:  # noqa: BLE001
            print(f"    tentativa {i}/{tentativas} falhou: {e}", flush=True)
            time.sleep(10 * i)
    return "FALHOU"


def main():
    falhas = []
    for ano in range(c.ANO_INI, c.ANO_FIM + 1):
        for nome, func in (("oisst", obter_oisst), ("chirps", obter_chirps)):
            destino = c.DIR_BRUTO / nome / f"{nome}_{ano}.nc"
            res = tentar(func, ano, destino)
            print(f"{nome} {ano}: {res}", flush=True)
            if res == "FALHOU":
                falhas.append(destino.name)
    if falhas:
        print("\nArquivos que falharam (rode de novo):", ", ".join(falhas))
        sys.exit(1)
    print("\nDownload completo.")


if __name__ == "__main__":
    main()

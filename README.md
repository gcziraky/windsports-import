# windsports-import

Időjárásmodell-importálók a [windsports.hu](https://windsports.hu) szél-előrejelző oldalhoz.
A GitHub Actions óránként letölti a nyílt modelladatokat, kiszámítja a spotok idősorát
(és egyes modelleknél a térképrétegeket), majd a site Cloudflare KV/R2 tárolójába írja.

| Workflow | Modell | Forrás és licenc |
|---|---|---|
| `ecmwf.yml` | ECMWF IFS | ECMWF nyílt adat, CC BY 4.0 |
| `icon.yml` | ICON-D2, ICON-EU | Deutscher Wetterdienst (DWD) nyílt adat, CC BY 4.0 |
| `geosphere.yml` | AROME-AT (térkép) | GeoSphere Austria, CC BY 4.0 |
| `aladin.yml` | ALADIN-CZ | Český hydrometeorologický ústav (ČHMÚ) nyílt adat, CC BY 4.0 |
| `gfs.yml` | GFS | NOAA/NCEP, közkincs |

Az importált értékek az eredeti adatokból interpolált, átváltott értékek; az adatokon módosítás történt.

## Beállítás

- Repository secret: `CLOUDFLARE_API_TOKEN` (Workers KV Storage: Edit, Workers R2 Storage: Edit a windsports fiókra).
- `config/*.json`: a cél KV-névtér és R2-vödör azonosítói (nem titkosak).
- A spotlistát a futás a site `/api/spots` végpontjáról olvassa.

Tesztek: `python -m unittest discover -s tests`

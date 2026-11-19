# AGENTS.md — CMOD

Instrucciones para cualquier agente de código (y humano) que trabaje en este repo.

## Proyecto

**CMOD** mide cómo cambian los parámetros morfológicos (n, R_e, q, PA, magnitud) de una galaxia
local al llevarla a mayor z, según el efecto CMOD (Papaderos, Östlin & Breda 2023, A&A 673, A30).
Entrada: cubos de Polis Papaderos (`<gal>_VBINxxx_SL_zSimJ_<filtro>.fits`), 109 frames de z=0 a
5.4 con Δz=0.05, en mag/arcsec², 0.2″/px, Zp=25, con padding = 0 y valores constantes por celdas
de Voronoi. Ajuste Sérsic con GALFIT 3.0.5 e imfit 1.9.0.

Estado del proyecto, historia del código y bugs conocidos: nota de la bóveda
`02 - PROYECTOS/TFG/CMOD - Estado del proyecto (2026-11).md` (fuente de verdad).

## Reglas críticas

1. **Física intocable sin permiso.** No cambiar cosmología, conversiones fotométricas,
   normalización de la PSF, remuestreo ni oscurecimiento sin explicar qué cambia y por qué y
   recibir el OK del responsable. La rama `v2` primero **migra** la física del código del
   Máster (2025); la corrige después, pieza a pieza.
2. **`legacy/` es de solo lectura.** Se ejecuta para generar oráculos; nunca se arregla. Ningún
   formateador ni hook lo toca (excluido en ruff, mypy y pre-commit).
3. **Nada sin test.** Cada función migrada lleva un test contra la salida del legacy (oráculo).
4. **Datos fuera de git.** `data/` y `runs/` están ignorados. En git solo van recortes
   minúsculos en `tests/data/`. No borrar nada en `data/`, `CMOD_local/`, `TFG_scripts/` ni
   `Sample4Victor_*`.
5. **Git:** trabajo en `v2`; `main` y sus tags no se tocan. Sin push, PR ni reescritura del
   historial sin permiso.

## Stack y convenciones

- Python ≥ 3.10 (desarrollo en 3.13), gestionado con **uv** (`pyproject.toml` + `uv.lock` en
  git). Nunca `pip`. Versión con hatch-vcs a partir de las tags de git.
- Layout `src/`: paquete en `src/cmod/`, tests en `tests/`.
- Configuración: **TOML** para el proyecto (`pyproject.toml`); **YAML** para las ejecuciones
  (`configs/`), validado con pydantic. Pocos ficheros genéricos: los valores por defecto, una
  tabla de galaxias y un YAML pequeño por ejecución que solo sobrescribe lo que cambia.
- `pathlib` siempre; nunca `os.chdir`. GALFIT/IMFIT se ejecutan con `cwd=` en un directorio
  temporal propio por ajuste, comprobando `returncode` y con timeout.
- `logging`, nunca `print` (ruff `T20`). Nada de `warnings.filterwarnings("ignore")` global.
- Tipos en todas las funciones. Validar entradas con `raise ValueError`, no con `assert`.
- Funciones puras para la física (arrays dentro, arrays fuera); la E/S, en los bordes.
- Un fallo de ajuste no desaparece: queda en la tabla de resultados con su estado.

## Salidas

Cada ejecución escribe en `runs/<fecha>_<nombre>/`:

```
manifest.json          commit, versiones de Python/paquetes/GALFIT/IMFIT, md5 de entradas
config.yaml            configuración resuelta (tras aplicar valores por defecto)
results.parquet        una tabla: galaxia, filtro, z, programa, etapa, versión + parámetros
cmod.log
work/<gal>/<filtro>/   intermedios (FITS, ficheros de entrada de GALFIT/IMFIT), solo si se piden
```

## Tests

- `tests/unit/`: rápidos, sin binarios ni datos pesados. Se ejecutan en CI.
- `tests/oracle/`: comparan contra los resultados del legacy guardados en `data/oracle/`.
- Marcadores `galfit`, `imfit`, `oracle`, `slow`: se omiten solos si falta el recurso.

## Rutina de calidad (antes de dar algo por terminado)

```bash
uv run ruff format .
uv run ruff check .
uv run mypy
uv run pytest
```

`pre-commit` ejecuta lo mismo en cada commit; la CI de GitHub ejecuta pre-commit y pytest.

## Estructura

```
src/cmod/          paquete
tests/unit/        tests rápidos
tests/oracle/      tests de paridad con el legacy
tests/data/        datos de prueba minúsculos (únicos FITS en git)
configs/           defaults, tabla de galaxias, runs/*.yaml
legacy/            código antiguo congelado (solo lectura), ver legacy/README.md
scripts/           utilidades (reproducción del legacy, comparación con oráculos)
data/              ignorado: raw/ (cubos), oracle/ (referencias), legacy_runs_v1/ (salidas de main)
runs/              ignorado: salidas de ejecuciones
docs/              documentación y decisiones
```

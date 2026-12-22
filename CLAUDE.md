# CLAUDE.md

Instrucciones para Claude (y cualquier colaborador) en este repositorio.

## Qué es
Modelo DEoS: velocidad y presión de detonación de un explosivo a partir de su composición,
densidad y entalpía de formación (Phys. Chem. Chem. Phys., 2022, 24, 8189-8195). Incluye el
script original (`deos.py`), hojas de cálculo (`ods_xls_ver/`), una interfaz web
(`index.html`) y la base de datos experimental (`datos/`). Autor: Fernando García Bastante
(CINTECX, Universidade de Vigo).

## Idioma y estilo
- Interfaz, mensajes, comentarios, commits y PR en español. El README está en inglés.
- La interfaz muestra coma decimal y admite coma o punto al escribir.
- Unidades: densidad en g/cm³, D en m/s, ΔH° y Q en cal/g. La presión se guarda en **kbar**
  en los CSV y se muestra en **GPa** en la interfaz (1 GPa = 10 kbar).
- Trabaja en una rama y abre un pull request; no hagas push directo a `main`.

## Arquitectura (no romper)
- `index.html` es un solo fichero, sin dependencias ni compilación: se abre con doble clic.
- `<script id="modelo">` es el núcleo de cálculo (`DEoS.calcular`), sin DOM; `<script id="base">`
  lee, escribe y mezcla los datos; `<script id="interfaz">` es la página.
- `deos.py`, las hojas de cálculo y `DEoS_Database.pdf` son los originales de referencia: no se
  modifican. El núcleo debe dar lo mismo que `deos.py`.
- Los bloques `datos-*` de `index.html` son una copia de `datos/*.csv`. No los edites a mano:
  cambia los CSV y ejecuta `python herramientas/incrustar_datos.py`.
- Los CSV usan `;`, coma decimal y UTF-8 con BOM, para que Excel los abra bien.
- Lo que añade el usuario se guarda en `localStorage` y nunca cambia la base publicada.

## Pruebas
    pip install -r tests/requirements.txt
    python -m playwright install chromium
    pytest -q tests

- Para usar un navegador ya instalado, pon su ruta en la variable `CHROME`.
- Ejecútalas antes de proponer cambios. El CI (`.github/workflows/pruebas.yml`) las repite en
  cada pull request. No relajes tolerancias para que pasen.
- Si amplías la base de datos, actualiza los recuentos de `test_recuentos`, los 540 casos de
  `test_igual_que_deos_py` y los 239 explosivos de la prueba de exportación.

# CLAUDE.md

Instrucciones para Claude (y cualquier colaborador) en este repositorio.

## Qué es
Modelo DEoS: velocidad y presión de detonación de un explosivo a partir de su composición,
densidad y entalpía de formación (Phys. Chem. Chem. Phys., 2022, 24, 8189-8195). Incluye el
script original (`deos.py`), hojas de cálculo (`ods_xls_ver/`), una interfaz web
(`index.html`) y la base de datos experimental (`data/`). Autor: Fernando García Bastante
(CINTECX, Universidade de Vigo).

## Idioma y estilo
- Interfaz en inglés (por defecto) y castellano, con un botón en la cabecera; la elección se guarda en
  `localStorage` (`deos-idioma`). README y CSV en inglés. Comentarios, commits y PR en español.
- En inglés se muestra punto decimal; en castellano, coma y espacio antes de `%`. Al escribir se admiten
  los dos. Los CSV (columnas, valores y nombres de fichero) no dependen del idioma.
- Unidades: densidad en g/cm³, D en m/s, ΔH° y Q en cal/g. La presión se guarda en **kbar**
  en los CSV y se muestra en **GPa** en la interfaz (1 GPa = 10 kbar).
- Trabaja en una rama y abre un pull request; no hagas push directo a `main`.

## Arquitectura (no romper)
- `index.html` es un solo fichero, sin dependencias ni compilación: se abre con doble clic.
- `<script id="idioma">` tiene los textos en castellano (`ES`, con el texto inglés como clave) y `tr()`.
  Escribe los textos en inglés, pásalos por `tr('… {0}', valor)` si los genera el código y añade su
  traducción a `ES`; los fijos del HTML se traducen solos. Los demás bloques no traducen: `modelo` lanza
  sus errores en inglés y `base` devuelve los motivos como `[texto, ...valores]`.
- `<script id="modelo">` es el núcleo de cálculo (`DEoS.calcular`), sin DOM; `<script id="base">`
  lee, escribe y mezcla los datos; `<script id="validacion">` calcula los errores frente a las
  medidas, también sin DOM; `<script id="interfaz">` es la página.
- `deos.py`, las hojas de cálculo y `DEoS_Database.pdf` son los originales de referencia: no se
  modifican. El núcleo debe dar lo mismo que `deos.py`.
- Los bloques `data-*` de `index.html` son una copia de `data/*.csv`. No los edites a mano:
  cambia los CSV y ejecuta `python tools/embed_data.py`.
- Los CSV usan `;`, coma decimal y UTF-8 con BOM, para que Excel los abra bien.
- Lo que añade el usuario se guarda en `localStorage` y nunca cambia la base publicada.
- Al importar y en `localStorage` se admiten también las columnas de la versión en español
  (`acronimo`, `densidad_g_cm3`…): no quites esa conversión.
- DEoS se ajustó primero con 10 datos y al final con toda la base: la pestaña «Validation» mide la
  calidad del ajuste, no una validación independiente, y debe seguir diciéndolo.

## Pruebas
    pip install -r tests/requirements.txt
    python -m playwright install chromium
    pytest -q tests

- Para usar un navegador ya instalado, pon su ruta en la variable `CHROME`.
- Ejecútalas antes de proponer cambios. El CI (`.github/workflows/pruebas.yml`) las repite en
  cada pull request. No relajes tolerancias para que pasen.
- Si amplías la base de datos, actualiza los recuentos de `test_recuentos`, los 540 casos de
  `test_igual_que_deos_py`, los 239 explosivos de la prueba de exportación y las cifras de las dos
  pruebas de validación.

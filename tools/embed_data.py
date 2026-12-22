"""Copia data/*.csv dentro de index.html, en sus bloques data-*.

Uso:
    python tools/embed_data.py          actualiza index.html
    python tools/embed_data.py --check  no escribe; termina con error si no está al día
"""
import re
import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parent.parent
PAGINA = RAIZ / 'index.html'
NOMBRES = ('explosives', 'measurements', 'references')


def incrustar(pagina, carpeta):
    """Devuelve el texto de la página con el contenido actual de los CSV."""
    for nombre in NOMBRES:
        # utf-8-sig quita el BOM; read_text unifica los saltos de línea
        csv = (carpeta / f'{nombre}.csv').read_text(encoding='utf-8-sig').rstrip('\n') + '\n'
        if '</script' in csv.lower():
            raise ValueError(f'{nombre}.csv contains "</script", which would break the page')
        patron = rf'(<script type="text/csv" id="data-{nombre}">\n).*?(</script>)'
        pagina, n = re.subn(patron, lambda m: m[1] + csv + m[2], pagina, flags=re.S)
        if n != 1:
            raise ValueError(f'index.html must have exactly one data-{nombre} block (found {n})')
    return pagina


def main():
    actual = PAGINA.read_text(encoding='utf-8')
    nueva = incrustar(actual, RAIZ / 'data')
    if nueva == actual:
        print('index.html is up to date with data/*.csv')
        return 0
    if '--check' in sys.argv[1:]:
        print('index.html is out of date: run python tools/embed_data.py')
        return 1
    PAGINA.write_text(nueva, encoding='utf-8', newline='\n')
    print('index.html updated with data/*.csv')
    return 0


if __name__ == '__main__':
    sys.exit(main())

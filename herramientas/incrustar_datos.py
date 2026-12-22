"""Copia datos/*.csv dentro de index.html, en sus bloques datos-*.

Uso:
    python herramientas/incrustar_datos.py              actualiza index.html
    python herramientas/incrustar_datos.py --comprobar  no escribe; termina con
                                                        error si no está al día
"""
import re
import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parent.parent
PAGINA = RAIZ / 'index.html'
NOMBRES = ('explosivos', 'medidas', 'referencias')


def incrustar(pagina, carpeta):
    """Devuelve el texto de la página con el contenido actual de los CSV."""
    for nombre in NOMBRES:
        # utf-8-sig quita el BOM; read_text unifica los saltos de línea
        csv = (carpeta / f'{nombre}.csv').read_text(encoding='utf-8-sig').rstrip('\n') + '\n'
        if '</script' in csv.lower():
            raise ValueError(f'{nombre}.csv contiene «</script», que rompería la página')
        patron = rf'(<script type="text/csv" id="datos-{nombre}">\n).*?(</script>)'
        pagina, n = re.subn(patron, lambda m: m[1] + csv + m[2], pagina, flags=re.S)
        if n != 1:
            raise ValueError(f'index.html debe tener un solo bloque datos-{nombre} (hay {n})')
    return pagina


def main():
    actual = PAGINA.read_text(encoding='utf-8')
    nueva = incrustar(actual, RAIZ / 'datos')
    if nueva == actual:
        print('index.html está al día con datos/*.csv')
        return 0
    if '--comprobar' in sys.argv[1:]:
        print('index.html no está al día: ejecuta python herramientas/incrustar_datos.py')
        return 1
    PAGINA.write_text(nueva, encoding='utf-8', newline='\n')
    print('index.html actualizado con datos/*.csv')
    return 0


if __name__ == '__main__':
    sys.exit(main())

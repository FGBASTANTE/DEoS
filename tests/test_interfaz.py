"""Pruebas de index.html frente a deos.py, la hoja de Excel y los CSV de datos/."""
import csv
import importlib.util
import os
import subprocess
import sys
from pathlib import Path

import openpyxl
import pytest
from playwright.sync_api import sync_playwright

RAIZ = Path(__file__).resolve().parent.parent
EXCEL = RAIZ / 'ods_xls_ver' / 'DEoS_Version_2016_x64_Excel.xlsm'
CALCULAR = 'casos => casos.map(c => DEoS.calcular(c))'


def leer_csv(ruta):
    with open(ruta, encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter=';'))


def num(s):
    return float(s.replace(',', '.'))


@pytest.fixture(scope='session')
def navegador():
    ruta = os.environ.get('CHROME')
    with sync_playwright() as pw:
        nav = pw.chromium.launch(**({'executable_path': ruta} if ruta else {}))
        yield nav
        nav.close()


@pytest.fixture
def pagina(navegador):
    """Página recién abierta, sin datos guardados; falla si hay errores de JavaScript."""
    ctx = navegador.new_context(accept_downloads=True)
    p = ctx.new_page()
    errores = []
    p.on('pageerror', lambda e: errores.append(str(e)))
    p.goto((RAIZ / 'index.html').as_uri())
    yield p
    ctx.close()
    assert not errores


@pytest.fixture(scope='session')
def deos(tmp_path_factory):
    """deos.py original. Al importarlo escribe un CSV: se hace en una carpeta temporal."""
    antes, argv = os.getcwd(), sys.argv
    os.chdir(tmp_path_factory.mktemp('deos'))
    sys.argv = ['deos.py']
    try:
        spec = importlib.util.spec_from_file_location('deos', RAIZ / 'deos.py')
        modulo = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(modulo)
    finally:
        os.chdir(antes)
        sys.argv = argv
    return modulo


def descargar(pagina, boton, destino):
    with pagina.expect_download() as d:
        pagina.click(boton)
    d.value.save_as(destino)
    return destino


def test_datos_al_dia():
    r = subprocess.run([sys.executable, RAIZ / 'herramientas' / 'incrustar_datos.py', '--comprobar'])
    assert r.returncode == 0


def test_recuentos(pagina):
    """Los mismos recuentos que DEoS_Database.pdf."""
    medidas = leer_csv(RAIZ / 'datos' / 'medidas.csv')
    assert len(leer_csv(RAIZ / 'datos' / 'explosivos.csv')) == 238
    assert len(medidas) == 540
    assert sum(m['D_m_s'] != '' for m in medidas) == 519
    assert sum(m['P_kbar'] != '' for m in medidas) == 263
    assert pagina.evaluate('[Base.E0.length, Base.M0.length]') == [238, 540]
    # Ninguna fila defectuosa ni medida sin su explosivo
    assert pagina.evaluate('''[...Base.E0.map(Base.malE), ...Base.M0.map(Base.malM),
        ...Base.M0.map(m => Base.buscar(m.acronimo) ? '' : m.acronimo)].filter(Boolean)''') == []


def test_igual_que_deos_py(pagina, deos):
    exp = {e['acronimo'].lower(): e for e in leer_csv(RAIZ / 'datos' / 'explosivos.csv')}
    casos = []
    for m in leer_csv(RAIZ / 'datos' / 'medidas.csv'):
        e = exp[m['acronimo'].lower()]
        casos.append(dict(rho=num(m['densidad_g_cm3']), C=num(e['C']), H=num(e['H']), N=num(e['N']),
                          O=num(e['O']), W=num(e['X_pct']), HR=num(e['dH_cal_g'])))
    assert len(casos) == 540
    for caso, r in zip(casos, pagina.evaluate(CALCULAR, casos)):
        _, mw, tipo, D, P, q, g, alfa, Do, w = deos.main(**caso)
        assert r['tipo'] == tipo
        assert [r[k] for k in ('mw', 'D', 'P', 'q', 'g', 'alfa', 'Do', 'w')] == pytest.approx(
            [float(x) for x in (mw, D, P, q, g, alfa, Do, w)], rel=1e-12), caso


def test_igual_que_excel(pagina):
    """Los 7 ejemplos de la hoja (filas 9 a 15), con los valores que guardó Excel."""
    hoja = openpyxl.load_workbook(EXCEL, data_only=True)['DEoS']
    filas = [[c.value for c in f] for f in hoja['C9:S15']]
    # C densidad, D ΔH°, E-H moles, I otros elementos en tanto por uno
    casos = [dict(rho=f[0], HR=f[1], C=f[2], H=f[3], N=f[4], O=f[5], W=f[6] * 100) for f in filas]
    assert len(casos) == 7
    for f, r in zip(filas, pagina.evaluate(CALCULAR, casos)):
        # K mw, L D, M P (kbar), N γ, O Q, P Jones, Q Grüneisen, R w, S Do
        obtenido = [r['mw'], r['D'], r['P'] * 10, r['g'], r['q'], r['alfa'], r['grun'], r['w'], r['Do']]
        assert obtenido == pytest.approx(f[8:17], rel=1e-9)


def test_entrada_y_avisos(pagina):
    for campo, valor in dict(rho='1,90', C='2.30', H='2,23', N='2,21', O='2,21', W='3,81', HR='-205,5').items():
        pagina.fill('#' + campo, valor)
    # Ejemplo de deos.py: D = 7878,01 m/s y P = 28,92 GPa
    assert pagina.inner_text('#kD') == '7878'
    assert pagina.inner_text('#kP') == '28,9'
    assert pagina.inner_text('#aviso') == ''
    pagina.fill('#rho', '0,9')
    assert 'mayores que 1 g/cm³' in pagina.inner_text('#aviso')
    pagina.fill('#rho', '1,9')
    pagina.fill('#W', '12')
    assert 'menos de un 10 %' in pagina.inner_text('#aviso')
    pagina.fill('#W', '0')
    pagina.fill('#C', 'abc')
    assert 'Falta o no es válido: C' in pagina.inner_text('#aviso')
    assert pagina.inner_text('#kD') == '—'
    assert pagina.is_disabled('#bCsv')
    pagina.fill('#C', '2,3')
    pagina.fill('#HR', '-5000')
    assert 'negativo o nulo' in pagina.inner_text('#aviso')


def test_anadir_exportar_importar_y_borrar(pagina, navegador, tmp_path):
    for campo, valor in dict(acr='prueba-1', rho='1,7', C='1,5', H='2,5', N='2,5', O='2,6', W='0', HR='10').items():
        pagina.fill('#' + campo, valor)
    pagina.click('#guardar summary')
    pagina.fill('#nomLargo', 'Explosivo; de "prueba"')
    pagina.click('#bExp')
    pagina.click('#zMed summary')
    for campo, valor in dict(mR='1,7', mD='8100', mP='29,5', mF='propia').items():
        pagina.fill('#' + campo, valor)
    pagina.click('#bMed')
    cuenta = '[Base.S.E.length, Base.S.M.length]'
    pagina.reload()     # se conservan en el navegador
    assert pagina.evaluate(cuenta) == [1, 1]

    exp = descargar(pagina, '#bDE', tmp_path / 'explosivos.csv')
    med = descargar(pagina, '#bDM', tmp_path / 'medidas.csv')
    filas = leer_csv(exp)
    assert len(filas) == 239
    assert filas[-1]['nombre'] == 'Explosivo; de "prueba"'
    ultima = leer_csv(med)[-1]
    assert (ultima['acronimo'], ultima['D_m_s'], ultima['P_kbar']) == ('prueba-1', '8100', '295')

    # En otro navegador: la segunda importación no duplica nada
    ctx = navegador.new_context()
    otra = ctx.new_page()
    otra.goto((RAIZ / 'index.html').as_uri())
    for texto in ('Importados 1 explosivos y 1 medidas', 'Importados 0 explosivos y 0 medidas'):
        otra.set_input_files('#fImp', [exp, med])
        otra.wait_for_function('t => document.getElementById("mImp").textContent.includes(t)', arg=texto)
        assert otra.evaluate(cuenta) == [1, 1]
    ctx.close()

    # Borrar pide una segunda pulsación
    pagina.select_option('#solo', 'mio')
    boton = pagina.locator('[data-be]')
    boton.click()
    assert pagina.evaluate(cuenta) == [1, 1]
    boton.click()
    assert pagina.evaluate(cuenta) == [0, 0]


def test_mezclar_no_pisa_la_base(pagina):
    r = pagina.evaluate('''() => {
      const antes = JSON.stringify(Base.E0), hmx = Base.buscar('hmx');
      const m = {acronimo:'hmx', densidad_g_cm3:1.5, D_m_s:7777, P_kbar:null, referencia:'x', nota:''};
      const r = Base.mezclar([{...hmx, C: hmx.C + 1}], [m]);
      return {r, igual: antes === JSON.stringify(Base.E0), medida: Base.S.M[0].acronimo};
    }''')
    assert r['igual']
    assert r['r']['renombrados'] == ['hmx (2)']
    assert r['medida'] == 'hmx (2)'

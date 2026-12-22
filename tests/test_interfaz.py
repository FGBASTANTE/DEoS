"""Pruebas de index.html frente a deos.py, la hoja de Excel y los CSV de data/."""
import csv
import importlib.util
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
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
    r = subprocess.run([sys.executable, RAIZ / 'tools' / 'embed_data.py', '--check'])
    assert r.returncode == 0


def test_recuentos(pagina):
    """Los mismos recuentos que DEoS_Database.pdf."""
    medidas = leer_csv(RAIZ / 'data' / 'measurements.csv')
    assert len(leer_csv(RAIZ / 'data' / 'explosives.csv')) == 238
    assert len(medidas) == 540
    assert sum(m['D_m_s'] != '' for m in medidas) == 519
    assert sum(m['P_kbar'] != '' for m in medidas) == 263
    assert pagina.evaluate('[Base.E0.length, Base.M0.length]') == [238, 540]
    # Ninguna fila defectuosa ni medida sin su explosivo
    assert pagina.evaluate('''[...Base.E0.map(Base.malE), ...Base.M0.map(Base.malM),
        ...Base.M0.map(m => Base.buscar(m.acronym) ? '' : m.acronym)].filter(Boolean)''') == []


def test_igual_que_deos_py(pagina, deos):
    exp = {e['acronym'].lower(): e for e in leer_csv(RAIZ / 'data' / 'explosives.csv')}
    casos = []
    for m in leer_csv(RAIZ / 'data' / 'measurements.csv'):
        e = exp[m['acronym'].lower()]
        casos.append(dict(rho=num(m['density_g_cm3']), C=num(e['C']), H=num(e['H']), N=num(e['N']),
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
    for campo, valor in dict(rho='1.90', C='2,30', H='2,23', N='2,21', O='2,21', W='3,81', HR='-205,5').items():
        pagina.fill('#' + campo, valor)
    # Ejemplo de deos.py: D = 7878,01 m/s y P = 28,92 GPa
    assert pagina.inner_text('#kD') == '7878'
    assert pagina.inner_text('#kP') == '28.9'
    assert pagina.inner_text('#aviso') == ''
    pagina.fill('#rho', '0,9')
    assert 'above 1 g/cm³' in pagina.inner_text('#aviso')
    pagina.fill('#rho', '1,9')
    pagina.fill('#W', '12')
    assert 'less than 10%' in pagina.inner_text('#aviso')
    pagina.fill('#W', '0')
    pagina.fill('#C', 'abc')
    assert 'Missing or not valid: C' in pagina.inner_text('#aviso')
    assert pagina.inner_text('#kD') == '—'
    assert pagina.is_disabled('#bCsv')
    pagina.fill('#C', '2,3')
    pagina.fill('#HR', '-5000')
    assert 'negative or zero' in pagina.inner_text('#aviso')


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

    pagina.click('#tabDatabase')
    exp = descargar(pagina, '#bDE', tmp_path / 'explosives.csv')
    med = descargar(pagina, '#bDM', tmp_path / 'measurements.csv')
    filas = leer_csv(exp)
    assert len(filas) == 239
    assert filas[-1]['name'] == 'Explosivo; de "prueba"'
    ultima = leer_csv(med)[-1]
    assert (ultima['acronym'], ultima['D_m_s'], ultima['P_kbar']) == ('prueba-1', '8100', '295')

    # En otro navegador: la segunda importación no duplica nada
    ctx = navegador.new_context()
    otra = ctx.new_page()
    otra.goto((RAIZ / 'index.html').as_uri())
    for texto in ('Imported: explosives, 1; measurements, 1.', 'Imported: explosives, 0; measurements, 0.'):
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
      const m = {acronym:'hmx', density_g_cm3:1.5, D_m_s:7777, P_kbar:null, reference:'x', note:''};
      const r = Base.mezclar([{...hmx, C: hmx.C + 1}], [m]);
      return {r, igual: antes === JSON.stringify(Base.E0), medida: Base.S.M[0].acronym};
    }''')
    assert r['igual']
    assert r['r']['renombrados'] == ['hmx (2)']
    assert r['medida'] == 'hmx (2)'


def test_admite_datos_de_la_version_en_espanol(pagina, tmp_path):
    """CSV con las columnas antiguas y datos ya guardados en el navegador."""
    exp, med = tmp_path / 'explosivos.csv', tmp_path / 'medidas.csv'
    exp.write_text('acronimo;nombre;C;H;N;O;X_pct;dH_cal_g;referencia\n'
                   'viejo;Explosivo viejo;1,5;2,5;2,5;2,6;0;10;r1\n', encoding='utf-8')
    med.write_text('acronimo;densidad_g_cm3;D_m_s;P_kbar;referencia;nota\nviejo;1,7;8100;295;r2;n\n',
                   encoding='utf-8')
    pagina.set_input_files('#fImp', [exp, med])
    pagina.wait_for_function('document.getElementById("mImp").textContent.includes("explosives, 1; measurements, 1.")')
    esperado = [{'acronym': 'viejo', 'name': 'Explosivo viejo', 'C': 1.5, 'H': 2.5, 'N': 2.5, 'O': 2.6,
                 'X_pct': 0, 'dH_cal_g': 10, 'reference': 'r1'},
                {'acronym': 'viejo', 'density_g_cm3': 1.7, 'D_m_s': 8100, 'P_kbar': 295,
                 'reference': 'r2', 'note': 'n'}]
    datos = '[...Base.S.E, ...Base.S.M]'
    assert pagina.evaluate(datos) == esperado
    pagina.evaluate("""() => localStorage.setItem('deos-datos-v1', JSON.stringify({
      E: [{acronimo:'viejo', nombre:'Explosivo viejo', C:1.5, H:2.5, N:2.5, O:2.6, X_pct:0, dH_cal_g:10, referencia:'r1'}],
      M: [{acronimo:'viejo', densidad_g_cm3:1.7, D_m_s:8100, P_kbar:295, referencia:'r2', nota:'n'}]}))""")
    pagina.reload()
    assert pagina.evaluate(datos) == esperado


def test_validacion_igual_que_deos_py(pagina, deos):
    """Estadísticas de la pestaña frente a las calculadas aquí con deos.py."""
    exp = {e['acronym'].lower(): e for e in leer_csv(RAIZ / 'data' / 'explosives.csv')}
    pares = {'D': [], 'P': []}      # (medida, calculado, grupo, tramo)
    for m in leer_csv(RAIZ / 'data' / 'measurements.csv'):
        e = exp[m['acronym'].lower()]
        C, H, N, O, W, HR = (num(e[k]) for k in ('C', 'H', 'N', 'O', 'X_pct', 'dH_cal_g'))
        rho = num(m['density_g_cm3'])
        _, _, _, D, P, *_ = deos.main(rho=rho, C=C, H=H, N=N, O=O, W=W, HR=HR)
        grupo = 3 if W > 0 else 2 if C == 0 else 1 if H == 0 else 0
        tramo = int(np.searchsorted([1.2, 1.4, 1.6, 1.8], rho, side='right'))
        if m['D_m_s']:
            pares['D'].append((num(m['D_m_s']), float(D), grupo, tramo))
        if m['P_kbar']:
            pares['P'].append((num(m['P_kbar']) / 10, float(P), grupo, tramo))

    res = pagina.evaluate('''() => {
      const f = Validacion.comparar(Base.M0, Base.buscar).filas, r = {};
      for (const k of ['D', 'P']) r[k] = [f, ...[0,1,2,3].map(g => f.filter(x => x.grupo === g)),
        ...[0,1,2,3,4].map(t => f.filter(x => x.tramo === t))].map(x => Validacion.resumen(x, k));
      return r;
    }''')
    for k, filas in pares.items():
        a = np.array(filas)
        partes = [a] + [a[a[:, 2] == g] for g in range(4)] + [a[a[:, 3] == t] for t in range(5)]
        for parte, r in zip(partes, res[k], strict=True):
            if not len(parte):
                assert r is None
                continue
            med, calc = parte[:, 0], parte[:, 1]
            err = calc / med - 1
            esperado = [len(parte), err.mean(), abs(err).mean(), np.sqrt((err**2).mean()),
                        np.sqrt(((calc - med)**2).mean()), (abs(err) <= .05).mean(), (abs(err) <= .1).mean()]
            assert [r[c] for c in ('n', 'medio', 'absoluto', 'rms', 'rmse', 'en5', 'en10')] == pytest.approx(
                esperado, rel=1e-9, abs=1e-12)
    # Estadísticas de DEoS_Database.pdf
    assert [res['D'][0]['n'], res['P'][0]['n']] == [519, 263]
    assert [round(res[k][0][c] * 100, 1) for k in 'DP' for c in ('absoluto', 'rms')] == [1.3, 1.7, 4.9, 6.0]


def test_pestana_validacion(pagina, tmp_path):
    pagina.click('#tabValidation')
    assert pagina.is_hidden('#pCalculator')
    assert 'not an independent validation' in pagina.inner_text('#pValidation')
    fila = pagina.locator('#vTotal tr').first.locator('td').all_inner_texts()
    assert (fila[1], fila[3], fila[4], fila[7]) == ('519', '1.3%', '1.7%', '100%')
    assert [pagina.locator(f'#{g} .pt').count() for g in ('vD', 'vP', 'vDe', 'vPe')] == [519, 263, 519, 263]

    filas = leer_csv(descargar(pagina, '#bVal', tmp_path / 'v.csv'))
    assert len(filas) == 540
    assert {f['source'] for f in filas} == {'database'}

    # El mayor error de D abre la calculadora con su explosivo y su densidad
    assert pagina.locator('#vMaxD tr').count() == 10
    pagina.locator('#vMaxD button').first.click()
    assert pagina.is_visible('#pCalculator')
    assert (pagina.input_value('#acr'), pagina.input_value('#rho')) == ('H2O2/H2O (90,5/9,5)', '1.39')

    # Los datos propios entran al añadirlos y se pueden ver aparte
    for campo, valor in dict(mR='1.39', mD='6300').items():
        pagina.locator('#' + campo).evaluate('(e, v) => e.value = v', valor)
    pagina.locator('#bMed').evaluate('b => b.click()')
    pagina.click('#tabValidation')
    assert pagina.locator('#vD .pt').count() == 520
    pagina.select_option('#vSolo', 'mio')
    assert pagina.locator('#vD .pt').count() == 1
    assert 'No data.' in pagina.inner_text('#vP')
    pagina.select_option('#vSolo', 'base')
    assert pagina.locator('#vD .pt').count() == 519

    pagina.reload()     # la dirección conserva la pestaña
    assert pagina.is_visible('#pValidation')


# Textos que son iguales en los dos idiomas; los datos de la base (nombres y referencias) no se traducen
IGUALES = {
    'Fernando García Bastante', 'ORCID 0000-0003-1974-1549',
    'CINTECX, Universidade de Vigo · GESSMin · Escola de Enxeñaría de Minas e Enerxía',
    'Phys. Chem. Chem. Phys.', ', 2022, 24, 8189-8195,', 'doi:10.1039/D2CP00085G',
    'C (mol)', 'H (mol)', 'N (mol)', 'O (mol)', 'm/s', 'cal/g', 'ΔH° (cal/g)', 'Error', 'Ref.', 'RMSE',
    'CHNO', 'DEoS', 'data/', 'python tools/embed_data.py'}
# Cifras, con su unidad si la llevan, y símbolos
CIFRAS = re.compile(r'GPa( \(\d+ kbar\))?|[CHNO]|[^A-Za-z]*(mol|m/s|g|g/cm³|\(m/s\)/\(kg/m³\))?')
TEXTOS = """() => {     // el panel oculto se pinta al abrirlo
  const r = [document.title], sin = '[role=tabpanel][hidden],script,#bIdioma,#lista,.acr,.nom,td[title],#tRef';
  const w = document.createTreeWalker(document.body, NodeFilter.SHOW_TEXT);
  while (w.nextNode()) if (!w.currentNode.parentElement.closest(sin)) r.push(w.currentNode.data.trim());
  for (const a of ['placeholder', 'aria-label'])
    for (const e of document.querySelectorAll('body [' + a + ']')) if (!e.closest(sin)) r.push(e.getAttribute(a));
  return r.filter(Boolean);
}"""


def test_castellano_completo(pagina, tmp_path):
    """Recorre la página en los dos idiomas: ningún texto se queda en inglés."""
    exp, med = tmp_path / 'e.csv', tmp_path / 'm.csv'
    exp.write_text('acronym;name;C;H;N;O;X_pct;dH_cal_g;reference\n'
                   'hmx;otro;1;2;2;2;0;10;\nmalo;malo;x;1;1;1;0;1;\n;sin nombre;1;1;1;1;0;1;\n'
                   'nulo;nulo;0;0;0;0;0;1;\n', encoding='utf-8')
    med.write_text('acronym;density_g_cm3;D_m_s;P_kbar;reference;note\nhmx;1,5;7777;;x;\n'
                   'nadie;1,5;7777;;x;\n', encoding='utf-8')
    raro = tmp_path / 'raro.csv'
    raro.write_text('a;b\n1;2\n', encoding='utf-8')

    def medir(**valores):
        for campo, valor in valores.items():
            pagina.locator('#' + campo).evaluate('(e, v) => e.value = v', valor)
        pagina.locator('#bMed').evaluate('b => b.click()')

    def usar(acr):
        pagina.click('#tabCalculator')
        pagina.fill('#buscar', acr)

    pasos = [
        lambda: None,
        lambda: pagina.fill('#rho', '0.9'),
        lambda: pagina.fill('#W', '12'),
        lambda: pagina.fill('#HR', '-5000'),
        lambda: pagina.fill('#rho', ''),
        lambda: pagina.fill('#C', ''),
        lambda: [pagina.fill('#' + c, '0') for c in ('C', 'H', 'N', 'O', 'W')] + [pagina.fill('#rho', '1.5')],
        lambda: usar('H2O2/H2O (90,5/9,5)'),
        lambda: usar('BCHMX/VITON (97/3)'),
        lambda: medir(mR='1.79', mD=''),
        lambda: medir(mR='1.79', mD='8650', mF='3'),
        lambda: pagina.click('#tabValidation'),
        lambda: pagina.select_option('#vSolo', 'mio'),
        lambda: [usar('hmx'), medir(mR='1.5', mD='7000', mF='')],
        lambda: pagina.click('#tabValidation'),
        lambda: pagina.select_option('#vSolo', ''),
        lambda: pagina.click('#tabDatabase'),
        lambda: [pagina.set_input_files('#fImp', [exp, med, raro]),
                 pagina.wait_for_function("document.getElementById('mImp').textContent")],
        lambda: pagina.fill('#filtro', 'hmx (2)'),
        lambda: pagina.locator('[data-be]').first.click(),
        lambda: pagina.fill('#filtro', 'zzz'),
        lambda: [usar('hmx (2)'), pagina.fill('#acr', 'nuevo')],
        lambda: pagina.locator('#bExp').evaluate('b => b.click()'),
    ]
    for i, paso in enumerate(pasos):
        paso()
        ingles = pagina.evaluate(TEXTOS)
        pagina.click('#bIdioma')
        castellano = pagina.evaluate(TEXTOS)
        assert len(ingles) == len(castellano), i
        assert not {a for a, b in zip(ingles, castellano)
                    if a == b and a not in IGUALES and not CIFRAS.fullmatch(a)}, i
        pagina.click('#bIdioma')
        # Ida y vuelta; cambiar de idioma anula un borrado a medio confirmar
        assert pagina.evaluate(TEXTOS) == ['Delete' if a == 'Delete?' else a for a in ingles], i
    assert not {a for a in pagina.evaluate('[...Idioma.faltan]') if not CIFRAS.fullmatch(a)} - IGUALES


def test_idioma_numeros_csv_y_recarga(pagina, tmp_path):
    assert pagina.inner_text('#bIdioma') == 'Castellano'
    pagina.fill('#buscar', 'hmx')
    pagina.fill('#rho', '1.85')
    pagina.click('#zMed summary')
    pagina.fill('#mR', '1.7')
    gamma, P = pagina.inner_text('#kG'), pagina.inner_text('#kP')
    csv_en = descargar(pagina, '#bCsv', tmp_path / 'en.csv').read_bytes()
    pagina.click('#tabValidation')
    val_en = descargar(pagina, '#bVal', tmp_path / 'ven.csv').read_bytes()

    pagina.click('#bIdioma')
    assert pagina.inner_text('#bIdioma') == 'English'
    assert pagina.get_attribute('html', 'lang') == 'es'
    assert pagina.title() == 'DEoS · Parámetros de detonación de explosivos'
    assert 'no una validación independiente' in pagina.inner_text('#pValidation')
    fila = pagina.locator('#vTotal tr').first.locator('td').all_inner_texts()
    assert (fila[1], fila[3], fila[4], fila[7]) == ('519', '1,3\u00a0%', '1,7\u00a0%', '100\u00a0%')
    # Los CSV no dependen del idioma, tampoco su nombre
    assert descargar(pagina, '#bVal', tmp_path / 'ves.csv').read_bytes() == val_en
    pagina.click('#tabCalculator')
    with pagina.expect_download() as d:
        pagina.click('#bCsv')
    assert d.value.suggested_filename == 'DEoS_hmx_1.85.csv'
    d.value.save_as(tmp_path / 'es.csv')
    assert (tmp_path / 'es.csv').read_bytes() == csv_en
    # Los números ya escritos cambian de separador y el resultado es el mismo
    assert (pagina.input_value('#rho'), pagina.input_value('#mR')) == ('1,85', '1,7')
    assert [pagina.inner_text('#kG'), pagina.inner_text('#kP')] == [gamma.replace('.', ','), P.replace('.', ',')]

    # Notas de la base, y las referencias, que no se traducen
    pagina.fill('#buscar', 'BCHMX/VITON (97/3)')
    assert 'se toma como Viton A' in pagina.inner_text('#tMed')
    pagina.click('#tabValidation')
    pagina.locator('#vMaxD button').first.click()
    assert pagina.input_value('#rho') == '1,39'
    assert 'en lugar de H2O(g)' in pagina.inner_text('#tMed')

    pagina.reload()     # la elección se conserva
    assert pagina.inner_text('#tabCalculator') == 'Calculadora'
    assert ',' in pagina.input_value('#rho')
    pagina.click('#bIdioma')
    pagina.reload()
    assert pagina.inner_text('#tabCalculator') == 'Calculator'
    assert '.' in pagina.input_value('#rho')

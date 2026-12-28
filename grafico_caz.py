"""Enzimas activas sobre carbohidratos (CAZy) a partir de la tabla de anotaciones de eggNOG-mapper.
Genera por cada cepa: grafico por clase CAZy, grafico por familia y tablas CSV.
Uso:  python grafico_caz.py      Requiere: pip install pandas matplotlib
"""
import re
import pandas as pd
from collections import Counter
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

# ---------------- CONFIGURACION ----------------
# (nombre de la cepa para el titulo, archivo de anotaciones de eggNOG-mapper, prefijo de salida)
CEPAS = [
    ('Asaia sp. BMEF1', 'BMEF1nano_eggNOG_Mapper_annotations.tabular', 'CAZ_BMEF1'),
]
# ------------------------------------------------
CLASES = {'GH':'Glicósido hidrolasas (GH)','GT':'Glicosiltransferasas (GT)','PL':'Polisacárido liasas (PL)',
          'CE':'Carbohidrato esterasas (CE)','AA':'Actividades auxiliares (AA)','CBM':'Módulos de unión a carbohidratos (CBM)'}
# Colores: mismos tonos que la paleta pastel de los otros graficos, pero mas oscuros y saturados
COL = {'GH':'#76EEC6','GT':'#EEC591','PL':'#8EE5EE','CE':'#EE6AA7','AA':'#EE7AE9','CBM':'#EED2EE'}

def leer(archivo):
    df = pd.read_csv(archivo, sep='\t', dtype=str)
    df = df[~df.iloc[:, 0].str.startswith('##', na=False)]
    df.columns = [c.lstrip('#') for c in df.columns]
    return df

def clase_de(fam):
    return re.match(r'[A-Z]+', fam).group(0)

def barras_h(ax, etiquetas, valores, colores, titulo):
    ys = list(range(len(valores)))[::-1]
    ax.barh(ys, valores, color=colores, edgecolor='black', linewidth=0.4, height=0.8)
    for y, v in zip(ys, valores): ax.text(v + max(max(valores), 1)*0.01, y, str(v), va='center', fontsize=8)
    ax.set_yticks(ys); ax.set_yticklabels(etiquetas, fontsize=9)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))   # solo numeros enteros en el eje
    ax.set_xlabel('Número de genes', fontsize=11); ax.set_title(titulo, fontsize=13, loc='left')
    for s in ('top', 'right'): ax.spines[s].set_visible(False)

for nombre, archivo, pref in CEPAS:
    df = leer(archivo)
    caz = df['CAZy'].fillna('-')
    con = df[caz != '-']
    clase, fam, filas = Counter(), Counter(), []
    for q, d, x in zip(con['query'], con['Description'].fillna(''), con['CAZy']):
        fs = sorted(set(f.strip() for f in x.split(',') if f.strip() and f.strip() != '-'))
        clase.update(set(clase_de(f) for f in fs)); fam.update(fs)
        filas.append({'locus_tag': q, 'familias': ','.join(fs), 'clases': ','.join(sorted(set(clase_de(f) for f in fs))), 'descripcion': d[:100]})
    # 1) por clase (se muestran todas, aunque tengan 0 genes)
    orden = list(CLASES)
    fig, ax = plt.subplots(figsize=(9, 3.6), dpi=200)
    barras_h(ax, [CLASES[c] for c in orden], [clase.get(c, 0) for c in orden], [COL[c] for c in orden],
             f'Enzimas CAZy de {nombre}')
    fig.tight_layout(); fig.savefig(pref + '_clases.png', dpi=300, bbox_inches='tight'); fig.savefig(pref + '_clases.svg', bbox_inches='tight'); plt.close(fig)
    # 2) por familia, agrupadas por clase
    fs_ord = sorted(fam, key=lambda f: (orden.index(clase_de(f)), -fam[f], int(re.search(r'\d+', f).group(0))))
    fig, ax = plt.subplots(figsize=(9, 0.28*len(fs_ord) + 2), dpi=200)
    barras_h(ax, fs_ord, [fam[f] for f in fs_ord], [COL[clase_de(f)] for f in fs_ord], f'Familias CAZy de {nombre}')
    ax.legend(handles=[Patch(fc=COL[c], ec='black', lw=0.4, label=CLASES[c]) for c in orden if clase.get(c, 0)], loc='lower right', frameon=False, fontsize=8.5)
    fig.tight_layout(); fig.savefig(pref + '_familias.png', dpi=300, bbox_inches='tight'); fig.savefig(pref + '_familias.svg', bbox_inches='tight'); plt.close(fig)
    # 3) tablas
    pd.DataFrame(filas).to_csv(pref + '_genes.csv', index=False, encoding='utf-8-sig')
    pd.DataFrame([{'familia': f, 'clase': clase_de(f), 'n_genes': fam[f]} for f in fs_ord]).to_csv(pref + '_familias.csv', index=False, encoding='utf-8-sig')
    print(f'{nombre}: {len(df)} genes anotados, {len(con)} con CAZy ({100*len(con)/len(df):.1f} %), {len(fam)} familias distintas')
    print('Genes por clase:', {c: clase.get(c, 0) for c in orden})

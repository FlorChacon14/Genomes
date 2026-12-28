"""Numeros EC (enzimas) a partir de la tabla de anotaciones de eggNOG-mapper.
Genera por cada cepa: grafico por clase EC, grafico de las subclases mas frecuentes y tablas CSV.
Uso:  python grafico_ec_BMEF1.py      Requiere: pip install pandas matplotlib
"""
import pandas as pd
from collections import Counter
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

# ---------------- CONFIGURACION ----------------
CEPAS = [
    ('BMEF1', 'BMEF1nano_eggNOG_Mapper_annotations.tabular', 'EC_BMEF1'),
]
TOP = 20   # subclases en el segundo grafico
# ------------------------------------------------
CLASES = {'1':'Oxidorreductasas','2':'Transferasas','3':'Hidrolasas','4':'Liasas','5':'Isomerasas','6':'Ligasas','7':'Translocasas'}
COL = {'1':'#FCCCFC','2':'#FCFCAC','3':'#BCFCAC','4':'#BCFCFC','5':'#DCCCFC','6':'#FCDCAC','7':'#E0E0E0'}
SUB = {'1.1':'Actúan sobre grupos CH-OH','1.2':'Actúan sobre grupos aldehído u oxo','1.3':'Actúan sobre enlaces CH-CH','1.4':'Actúan sobre grupos CH-NH2',
'1.5':'Actúan sobre grupos CH-NH','1.6':'Actúan sobre NADH o NADPH','1.7':'Actúan sobre otros compuestos nitrogenados','1.8':'Actúan sobre grupos con azufre',
'1.9':'Actúan sobre grupos hemo','1.10':'Actúan sobre difenoles','1.11':'Actúan sobre peróxido como aceptor','1.14':'Incorporan oxígeno molecular',
'1.17':'Actúan sobre grupos CH2','1.18':'Actúan sobre proteínas con hierro y azufre','1.97':'Otras oxidorreductasas',
'2.1':'Transfieren grupos de un carbono (metiltransferasas)','2.2':'Transfieren grupos aldehído o cetona','2.3':'Aciltransferasas','2.4':'Glicosiltransferasas',
'2.5':'Transfieren grupos alquilo o arilo','2.6':'Transfieren grupos nitrogenados (transaminasas)','2.7':'Transfieren grupos fosfato (quinasas)','2.8':'Transfieren grupos con azufre',
'3.1':'Actúan sobre enlaces éster','3.2':'Glicosilasas (glicosidasas)','3.4':'Actúan sobre enlaces peptídicos (peptidasas)','3.5':'Actúan sobre enlaces C-N no peptídicos',
'3.6':'Actúan sobre anhídridos ácidos (ATPasas, GTPasas)','3.7':'Actúan sobre enlaces C-C',
'4.1':'Liasas carbono-carbono','4.2':'Liasas carbono-oxígeno','4.3':'Liasas carbono-nitrógeno','4.4':'Liasas carbono-azufre','4.99':'Otras liasas',
'5.1':'Racemasas y epimerasas','5.2':'Isomerasas cis-trans','5.3':'Oxidorreductasas intramoleculares','5.4':'Transferasas intramoleculares (mutasas)','5.99':'Otras isomerasas',
'6.1':'Forman enlaces C-O (aminoacil-ARNt sintetasas)','6.2':'Forman enlaces C-S','6.3':'Forman enlaces C-N','6.4':'Forman enlaces C-C','6.5':'Forman enlaces éster fosfato'}

def leer(archivo):
    df = pd.read_csv(archivo, sep='\t', dtype=str)
    df = df[~df.iloc[:, 0].str.startswith('##', na=False)]
    df.columns = [c.lstrip('#') for c in df.columns]
    return df

def barras_h(ax, etiquetas, valores, colores, titulo):
    ys = list(range(len(valores)))[::-1]
    ax.barh(ys, valores, color=colores, edgecolor='black', linewidth=0.4, height=0.8)
    for y, v in zip(ys, valores): ax.text(v + max(valores)*0.01, y, str(v), va='center', fontsize=8)
    ax.set_yticks(ys); ax.set_yticklabels(etiquetas, fontsize=9)
    ax.set_xlabel('Número de genes', fontsize=11); ax.set_title(titulo, fontsize=13, loc='left')
    for s in ('top', 'right'): ax.spines[s].set_visible(False)

for nombre, archivo, pref in CEPAS:
    df = leer(archivo)
    ec = df['EC'].fillna('-')
    con = df[ec != '-']
    clase, sub, filas = Counter(), Counter(), []
    for q, d, x in zip(con['query'], con['Description'].fillna(''), con['EC']):
        es = sorted(set(e for e in x.split(',') if e and e != '-'))
        clase.update(set(e.split('.')[0] for e in es))
        sub.update(set('.'.join(e.split('.')[:2]) for e in es))
        for e in es: filas.append({'locus_tag': q, 'EC': e, 'clase': CLASES.get(e.split('.')[0], ''), 'descripcion': d[:100]})
    # 1) clases
    cs = sorted(clase)
    fig, ax = plt.subplots(figsize=(9, 3.6), dpi=200)
    barras_h(ax, [f'{c}. {CLASES.get(c,"")}' for c in cs], [clase[c] for c in cs], [COL.get(c, '#ccc') for c in cs],
             f'Clases enzimáticas (EC) de {nombre}')
    fig.tight_layout(); fig.savefig(pref + '_clases.png', dpi=300, bbox_inches='tight'); fig.savefig(pref + '_clases.svg', bbox_inches='tight'); plt.close(fig)
    # 2) subclases mas frecuentes
    top = sub.most_common(TOP)
    fig, ax = plt.subplots(figsize=(11, 7), dpi=200)
    barras_h(ax, [f'EC {k}  {SUB.get(k, "(sin descripción en el diccionario)")}' for k, v in top], [v for k, v in top],
             [COL[k.split('.')[0]] for k, v in top], f'Subclases EC más frecuentes en {nombre}')
    ax.legend(handles=[Patch(fc=COL[c], ec='black', lw=0.4, label=f'{c}. {CLASES[c]}') for c in cs], loc='lower right', frameon=False, fontsize=8.5)
    fig.tight_layout(); fig.savefig(pref + '_subclases.png', dpi=300, bbox_inches='tight'); fig.savefig(pref + '_subclases.svg', bbox_inches='tight'); plt.close(fig)
    # 3) tablas
    pd.DataFrame(filas).to_csv(pref + '_genes.csv', index=False, encoding='utf-8-sig')
    pd.DataFrame([{'subclase': k, 'descripcion': SUB.get(k, ''), 'n_genes': v} for k, v in sub.most_common()]).to_csv(pref + '_subclases.csv', index=False, encoding='utf-8-sig')
    print(f'{nombre}: {len(df)} genes anotados, {len(con)} con EC ({100*len(con)/len(df):.1f} %), {len(set(f["EC"] for f in filas))} numeros EC distintos')
    print('Clases:', dict(sorted(clase.items())))

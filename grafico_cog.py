"""Grafico de categorias COG a partir de la tabla de anotaciones de eggNOG-mapper.
Uso:  python grafico_cog.py
Edita la lista CEPAS de abajo (una linea por cepa) y ejecuta el script.
Requiere: pip install pandas matplotlib
"""
import pandas as pd
from collections import Counter
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

# ---------------- CONFIGURACION ----------------
# (nombre de la cepa, archivo de anotaciones de eggNOG-mapper, nombre del archivo de salida)
CEPAS = [
    ('BMEF1', 'BMEF1nano_eggNOG_Mapper__annotations_.tabular', 'COG_BMEF1'),
    # ('BA3',  'BA3_eggNOG_annotations.tabular',  'COG_BA3'),
    # ('BA4',  'BA4_eggNOG_annotations.tabular',  'COG_BA4'),
]
# ------------------------------------------------

ORDER=list('JAKLBDYVTMNZWUOXCGEFHIPQRS')
COL=["#FCCCFC","#FCDCFC","#FCDCEC","#FCDCDC","#FCDCCC","#FCFCDC","#FCFCCC","#FCFCBC","#FCFCAC","#ECFCAC","#DCFCAC","#CCFCAC","#BCFCAC","#ACFCAC","#9CFCAC","#9CFC9C","#BCFCFC","#CCFCFC","#DCFCFC","#DCECFC","#DCDCFC","#DCCCFC","#CCCCFC","#BCCCFC","#E0E0E0","#CCCCCC"]
ES={'J':'Traducción, estructura ribosomal y biogénesis','A':'Procesamiento y modificación del ARN','K':'Transcripción','L':'Replicación, recombinación y reparación','B':'Estructura y dinámica de la cromatina','D':'Control del ciclo celular, división celular y partición de cromosomas','Y':'Estructura nuclear','V':'Mecanismos de defensa','T':'Mecanismos de transducción de señales','M':'Biogénesis de pared, membrana y envoltura celular','N':'Motilidad celular','Z':'Citoesqueleto','W':'Estructuras extracelulares','U':'Tráfico intracelular, secreción y transporte vesicular','O':'Modificación postraduccional, recambio de proteínas y chaperonas','X':'Moviloma: profagos y transposones','C':'Producción y conversión de energía','G':'Transporte y metabolismo de carbohidratos','E':'Transporte y metabolismo de aminoácidos','F':'Transporte y metabolismo de nucleótidos','H':'Transporte y metabolismo de coenzimas','I':'Transporte y metabolismo de lípidos','P':'Transporte y metabolismo de iones inorgánicos','Q':'Biosíntesis, transporte y catabolismo de metabolitos secundarios','R':'Solo predicción de función general','S':'Función desconocida'}

def contar(archivo):
    # las lineas que empiezan con '##' son comentarios; la cabecera empieza con '#query'
    df = pd.read_csv(archivo, sep='\t', comment=None, skip_blank_lines=True, dtype=str,
                     skiprows=lambda i: False)
    df = df[~df.iloc[:, 0].str.startswith('##', na=False)]
    df.columns = [c.lstrip('#') for c in df.columns]
    cat = df['COG_category'].fillna('-')
    cat = cat[~cat.isin(['-', ''])]
    C = Counter()
    for letras in cat:
        for ch in letras:            # un gen puede tener mas de una letra
            C[ch] += 1
    return C, len(df), len(cat)

def graficar(C, titulo, salida):
    tot = sum(C.values())
    fig, ax = plt.subplots(figsize=(13, 5.2), dpi=200)
    y = [C.get(k, 0) for k in ORDER]
    ax.bar(range(26), y, color=COL, edgecolor='black', linewidth=0.4, width=0.85)
    for i, v in enumerate(y):
        if v: ax.text(i, v + max(y)*0.01, str(v), ha='center', va='bottom', fontsize=8)
    ax.set_xticks(range(26)); ax.set_xticklabels(ORDER, fontsize=10)
    ax.tick_params(axis='x', length=0)
    ax.set_xlabel('Categoría funcional', fontsize=11); ax.set_ylabel('Número de secuencias', fontsize=11)
    ax.set_title(titulo, fontsize=14, loc='left')
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    ax.set_xlim(-0.7, 25.7)
    h = [Patch(fc=COL[i], ec='black', lw=0.4, label=f'{k} : {ES[k]} ({100*C.get(k,0)/tot:.1f} %)') for i, k in enumerate(ORDER)]
    ax.legend(handles=h, loc='center left', bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=8.2, handlelength=1.6, labelspacing=0.55)
    fig.tight_layout()
    fig.savefig(salida + '.png', dpi=300, bbox_inches='tight')
    fig.savefig(salida + '.svg', bbox_inches='tight')
    plt.close(fig)

for nombre, archivo, salida in CEPAS:
    C, n_genes, n_cog = contar(archivo)
    graficar(C, f'Clasificación funcional COG de {nombre} (eggNOG-mapper)', salida)
    pd.DataFrame({'categoria': ORDER, 'descripcion': [ES[k] for k in ORDER], 'n': [C.get(k, 0) for k in ORDER]}).to_csv(salida + '.csv', index=False, encoding='utf-8-sig')
    print(f'{nombre}: {n_genes} genes en la tabla, {n_cog} con categoria COG, {sum(C.values())} asignaciones -> {salida}.png/.svg/.csv')

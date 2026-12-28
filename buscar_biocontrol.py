"""Busca genes candidatos asociados a biocontrol en una cepa, a partir de la anotacion de eggNOG-mapper
(y opcionalmente el GenBank de Bakta y las regiones de antiSMASH).
Es una LISTA CANDIDATA para revisar a mano: no demuestra que el gen sea funcional ni que haya actividad.
Uso:  python buscar_biocontrol.py        Requiere: pip install pandas openpyxl biopython
"""
import re
import pandas as pd
from openpyxl.styles import Font, PatternFill, Alignment

# ---------------- CONFIGURACION ----------------
# nombre, tabla de eggNOG-mapper, GenBank de Bakta (o None), prefijo de salida, regiones de antiSMASH
CEPAS = [
    dict(nombre='BMEF1',
         eggnog='BMEF1nano_eggNOG_Mapper_annotations.tabular',
         genbank='BMEF1_bakta.genbank',          # poner None si no lo tenes
         salida='Biocontrol_BMEF1',
         regiones=[('R1', 'T1PKS', 1159468, 1205815), ('R2', 'NRPS', 1343689, 1397125),
                   ('R3', 'Terpeno', 1737891, 1766853), ('R4', 'Cofactor redox', 2018720, 2040817)]),
    # dict(nombre='BA3', eggnog='BA3_annotations.tabular', genbank=None, salida='Biocontrol_BA3', regiones=[]),
]
# ------------------------------------------------

# Reglas por mecanismo. kw = palabras clave (regex, sin distinguir mayusculas) buscadas en producto + descripcion + nombre del gen
# ec = prefijos de numero EC, cazy = familias CAZy, excl = palabras que descartan el hallazgo (genes de mantenimiento)
REGLAS = {
 'Sideróforos: biosíntesis': dict(kw=r'siderophore (biosynthesis|synthetase)|enterobactin|vibriobactin|pyoverdin|pyochelin|aerobactin|achromobactin|isochorismate synthase|2,3-dihydroxybenzoate|phosphopantetheinyl transferase|nonribosomal', excl=r'receptor'),
 'Sideróforos: captación': dict(kw=r'siderophore.*receptor|ferric.*(siderophore|enterobactin|iron).*receptor|ferrichrome|\bfhu[A-Z]\b|\bfep[A-Z]\b|\bfec[A-Z]\b|\bcirA\b|heme.*receptor|\bhmu[A-Z]\b|\bexb[BD]\b|(?<![A-Za-z])tonB(?![-A-Za-z])|ExbB|ExbD|TonB system|siderophore-interacting'),
 'Compuestos volátiles': dict(kw=r'acetoin|acetolactate decarboxylase|butanediol|\balsS\b|\bbudA\b|\bbudB\b|\bbudC\b'),
 'Quitinasas': dict(kw=r'chitinase|chitosanase|chitin-binding|beta-N-acetylhexosaminidase|N-acetylglucosaminidase', ec=['3.2.1.14', '3.2.1.132', '3.2.1.52', '3.2.1.96'], cazy=['GH18', 'GH19', 'GH20']),
 'Glucanasas': dict(kw=r'glucanase|laminarinase|beta-1,3-glucan|beta-glucosidase', ec=['3.2.1.6', '3.2.1.39', '3.2.1.58', '3.2.1.73', '3.2.1.21'], cazy=['GH16', 'GH17', 'GH55', 'GH64', 'GH81', 'GH5', 'GH3']),
 'Proteasas (verificar péptido señal)': dict(kw=r'protease|endopeptidase|subtilisin|thermolysin|metalloprotease|serine protease|peptidase (family )?(M4|M13|M61|S8|S46|S1\b)|(M13|M61|S46) family|S1C|\bdeg[PQS]\b', excl=r'\bclp|\blon\b|ftsh|signal peptidase|rseP|\bhsl|\btld|prepilin|ATP-dependent|intramembrane|methionine|proteasome|processing peptidase|regulator|inhibitor|oligoendopeptidase|carboxyl-terminal|peptidase A2|aspartyl|S41'),
 'Lipasas y fosfolipasas': dict(kw=r'lipase|phospholipase|lecithinase', excl=r'lipase maturation|lipoprotein'),
 'PQQ y solubilización de fosfato': dict(kw=r'pyrroloquinoline|\bpqq[A-E]\b|PQQ-dependent|glucose dehydrogenase|\bgcd\b|phytase|alkaline phosphatase|acid phosphatase', excl=r'beta-propeller|gluconate|NAD\(P\)|glycerol'),
 'Fitohormonas y promoción del crecimiento': dict(kw=r'indole-3-pyruvate decarboxylase|1-aminocyclopropane-1-carboxylate deaminase|tryptophan 2-monooxygenase|nitrogenase|\bnif[HDKENB]\b|cytokinin|zeatin'),
 'Antibióticos y metabolitos específicos': dict(kw=r'phenazine|phloroglucinol|pyrrolnitrin|hydrogen cyanide|\bhcn[ABC]\b|surfactin|iturin|fengycin|bacillomycin|bacillaene|difficidin|macrolactin|zwittermicin|\bsrf[A-Z]\b|\bppsA|\bfenA|\bbaeA|\bdfnA'),
 'Policétido sintasas y NRPS (núcleo de BGC)': dict(kw=r'polyketide synthase|non-?ribosomal peptide synthetase|\bNRPS\b|\bPKS\b'),
 'Bacteriocinas y toxinas (antagonismo bacteriano)': dict(kw=r'bacteriocin|colicin|lantibiotic|microcin|\bcdiA\b|CdiA|\bsunT\b|\bcvpA\b', excl=r'antitoxin|toxin-antitoxin'),
}
def cazy_ok(cazy, fams):
    return [f for f in fams if f in set(cazy.replace(' ', '').split(','))]

def leer_eggnog(ruta):
    df = pd.read_csv(ruta, sep='\t', dtype=str)
    df = df[~df.iloc[:, 0].str.startswith('##', na=False)]
    df.columns = [c.lstrip('#') for c in df.columns]
    return df.fillna('-').set_index('query')

def leer_genbank(ruta):
    from Bio import SeqIO
    d = {}
    for rec in SeqIO.parse(ruta, 'genbank'):
        for f in rec.features:
            if f.type == 'CDS':
                lt = f.qualifiers.get('locus_tag', [''])[0]
                d[lt] = (int(f.location.start) + 1, int(f.location.end), '+' if f.location.strand == 1 else '-',
                         f.qualifiers.get('product', [''])[0], f.qualifiers.get('gene', [''])[0])
    return d

for c in CEPAS:
    egg = leer_eggnog(c['eggnog'])
    gb = leer_genbank(c['genbank']) if c.get('genbank') else {}
    filas = []
    for lt, x in egg.iterrows():
        ini, fin, hebra, prod, gen = gb.get(lt, ('', '', '', '', ''))
        texto = ' | '.join([prod, gen, x['Description'] if x['Description'] != '-' else '', x['Preferred_name'] if x['Preferred_name'] != '-' else ''])
        for mec, r in REGLAS.items():
            motivos = []
            m = re.search(r['kw'], texto, re.I) if r.get('kw') else None
            if m and not (r.get('excl') and re.search(r['excl'], texto, re.I)): motivos.append('texto: ' + m.group(0))
            ecs = [e for e in x['EC'].split(',') if any(e == p or e.startswith(p + '.') for p in r.get('ec', []))] if x['EC'] != '-' else []
            motivos += ['EC ' + e for e in ecs]
            motivos += ['CAZy ' + f for f in cazy_ok(x['CAZy'], r.get('cazy', []))] if x['CAZy'] != '-' else []
            if motivos:
                reg = next((n for n, t, a, b in c['regiones'] if ini != '' and ini >= a and fin <= b), '')
                filas.append({'Locus tag': lt, 'Inicio': ini, 'Fin': fin, 'Hebra': hebra, 'Producto (Bakta)': prod, 'Descripción (eggNOG)': x['Description'][:90],
                              'KO': x['KEGG_ko'].replace('ko:', ''), 'EC': x['EC'], 'CAZy': x['CAZy'], 'Región antiSMASH': reg,
                              'Mecanismo': mec, 'Motivo del hallazgo': '; '.join(motivos), 'Revisión (completar)': ''})
    for lt, (ini, fin, hebra, prod, gen) in gb.items():     # genes grandes dentro de regiones antiSMASH (posible nucleo, aunque esten como hipoteticos)
        reg = next((n for n, t, a, b in c['regiones'] if ini >= a and fin <= b), '')
        if reg and fin - ini + 1 >= 6000 and lt in egg.index and not any(f['Locus tag'] == lt and f['Mecanismo'].startswith('Policétido') for f in filas):
            x = egg.loc[lt]
            filas.append({'Locus tag': lt, 'Inicio': ini, 'Fin': fin, 'Hebra': hebra, 'Producto (Bakta)': prod, 'Descripción (eggNOG)': x['Description'][:90], 'KO': x['KEGG_ko'].replace('ko:', ''), 'EC': x['EC'], 'CAZy': x['CAZy'],
                          'Región antiSMASH': reg, 'Mecanismo': 'Policétido sintasas y NRPS (núcleo de BGC)', 'Motivo del hallazgo': f'gen de {(fin-ini+1)/1000:.1f} kb dentro de la región {reg}', 'Revisión (completar)': ''})
    tabla = pd.DataFrame(filas).sort_values(['Mecanismo', 'Locus tag'])
    resumen = tabla.groupby('Mecanismo')['Locus tag'].nunique().rename('N.º de genes').reset_index()
    with pd.ExcelWriter(c['salida'] + '.xlsx', engine='openpyxl') as w:
        tabla.to_excel(w, sheet_name='Candidatos', index=False); resumen.to_excel(w, sheet_name='Resumen', index=False)
        if c['regiones']: pd.DataFrame(c['regiones'], columns=['Región', 'Tipo', 'Inicio', 'Fin']).to_excel(w, sheet_name='Regiones antiSMASH', index=False)
        for ws in w.book.worksheets:
            for cell in ws[1]: cell.font = Font(bold=True, color='FFFFFF'); cell.fill = PatternFill('solid', fgColor='5B6B8C')
            for col in ws.columns: ws.column_dimensions[col[0].column_letter].width = min(60, max(len(str(col[0].value)) + 2, 14))
            ws.freeze_panes = 'A2'
    print(f"{c['nombre']}: {tabla['Locus tag'].nunique()} genes candidatos ({len(tabla)} filas) -> {c['salida']}.xlsx")
    print(resumen.to_string(index=False))

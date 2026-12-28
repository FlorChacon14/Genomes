import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from pycirclize import Circos
from pycirclize.parser import Genbank
# ---------------- CONFIGURACION ----------------
GENBANK = 'BMEF1_bakta.gbk'          # archivo GenBank de Bakta (en la misma carpeta que este script)
NOMBRE  = 'BMEF1'
SALIDA  = 'Genoma_circular_BMEF1'    # se generan .png y .svg
ORIC    = (2026075, 2026386)         # posicion del oriC (Bakta)
# Regiones de antiSMASH: (numero, tipo, inicio, fin, color)
BG = [('1','T1PKS',1159468,1205815,'#8c6bb1'),('2','NRPS',1343689,1397125,'#b2182b'),
      ('3','Terpeno',1737891,1766853,'#41ab5d'),('4','Redox',2018720,2040817,'#e08214')]
COL_POS = '#d0d0d0'   # CDS hebra + (gris claro)
COL_NEG = '#8c8c8c'   # CDS hebra - (gris oscuro)
ANCHO_MIN = 5000      # ancho minimo (pb) con que se dibujan los genes resaltados, para que se vean
# Genes asociados a biocontrol / promocion de crecimiento (solo por anotacion, no demuestran actividad)
# categoria: (color, [locus tags sin el prefijo BMEF1_])
BIOC = {
 'Sideróforos: biosíntesis':            ('#e7298a',['01206','01208','00871']),
 'Sideróforos: captación (TonB/Exb)':   ('#00a6d6',['00203','00418','00491','00647','00791','00835','00889','01013','01065','01071','01072','01073','01243','01245','01334','01607','01617','01679','01737','01914','01915','01916','01917','02088','02282','02356','02433','02662','02828','02954','03109','03111']),
 'Volátiles (acetoína/2,3-butanodiol)': ('#e6c200',['01126','01377']),
 'PQQ / solubilización de fosfato':     ('#7a4a2b',['01814','01815','01816','01817','01818','02307','02812']),
 'Enzimas hidrolíticas candidatas':     ('#3b3bb0',['00417','01015','01105','02483']),
 'Toxinas / bacteriocinas':             ('#222222',['00161','00277','02487']),
}
# ------------------------------------------------
gbk=Genbank(GENBANK)
L=gbk.range_size
circos=Circos(sectors={NOMBRE:L},space=0)
sec=circos.sectors[0]
sec.axis(fc='none',ec='none')
# ticks
t=sec.add_track((97,100))
t.axis(fc='#f2f2f2',ec='#444',lw=0.6)
t.xticks_by_interval(250000,outer=True,label_formatter=lambda v:f'{v/1e6:.2f} Mb'.replace('.',',') if v else '0',label_size=9,show_endlabel=False)
t.xticks_by_interval(50000,outer=True,tick_length=1,show_label=False)
# CDS +/-  (gris) y genes resaltados
cds_all=gbk.extract_features('CDS')
def lt(f): return f.qualifiers.get('locus_tag',[''])[0].replace('BMEF1_','')
def ensanchar(f,w=ANCHO_MIN):
    from Bio.SeqFeature import SeqFeature, FeatureLocation
    s_,e_=int(f.location.start),int(f.location.end)
    if e_-s_<w:
        c=(s_+e_)//2; s_=max(0,c-w//2); e_=min(L,c+w//2)
    return SeqFeature(FeatureLocation(s_,e_,strand=f.location.strand),type=f.type,qualifiers=f.qualifiers)
fw=sec.add_track((89,96),r_pad_ratio=0.0)
fw.genomic_features(gbk.extract_features('CDS',target_strand=1),plotstyle='box',fc=COL_POS,ec='none',lw=0)
rv=sec.add_track((82,88.5))
rv.genomic_features(gbk.extract_features('CDS',target_strand=-1),plotstyle='box',fc=COL_NEG,ec='none',lw=0)
# genes dentro de regiones antiSMASH: color de la region
for n,tp,s_,e_,c in BG:
    for f in cds_all:
        if f.location.start>=s_ and f.location.end<=e_:
            tr=fw if f.location.strand==1 else rv
            tr.genomic_features([ensanchar(f,1500)],plotstyle='box',fc=c,ec='none',lw=0)
# genes de biocontrol: color de la categoria (encima), en las hebras y en un anillo propio
bc=sec.add_track((72,79))
bc.axis(fc='none',ec='#cccccc',lw=0.3)
for cat,(col,ids) in BIOC.items():
    sel=[f for f in cds_all if lt(f) in ids]
    for f in sel:
        g=ensanchar(f)
        (fw if f.location.strand==1 else rv).genomic_features([g],plotstyle='box',fc=col,ec='none',lw=0)
        bc.genomic_features([g],plotstyle='box',fc=col,ec='none',lw=0)
# rRNA / tRNA
rn=sec.add_track((68,71))
rn.genomic_features(gbk.extract_features('rRNA'),fc='#d6604d',ec='#d6604d',lw=0.8)
rn.genomic_features(gbk.extract_features('tRNA'),fc='#2c7fb8',ec='#2c7fb8',lw=0.5)
# BGC regions
bg=sec.add_track((60,67))
for n,tp,s,e,c in BG:
    bg.rect(s,e,fc=c,ec=c)
    bg.text(f'R{n}',(s+e)/2,size=6.5,color='white',orientation='horizontal',adjust_rotation=False,fontweight='bold')
t.rect(ORIC[0]-9000,ORIC[1]+9000,fc='black',ec='black')
# GC skew
pos,skew=gbk.calc_gc_skew(window_size=5000,step_size=2000)
pos=np.array(pos);skew=np.array(skew)
sk=sec.add_track((44,57))
sk.axis(fc='none',ec='none')
m=np.abs(skew).max()
sk.fill_between(pos,np.where(skew>=0,skew,0),0,vmin=-m,vmax=m,color='#33a02c')
sk.fill_between(pos,np.where(skew<0,skew,0),0,vmin=-m,vmax=m,color='#e31a1c')
# GC content
pos2,gc=gbk.calc_gc_content(window_size=5000,step_size=2000)
pos2=np.array(pos2);gc=np.array(gc);mean=gbk.genome_gc_content if hasattr(gbk,'genome_gc_content') else gc.mean()
dv=gc-gc.mean();mm=np.abs(dv).max()
ct=sec.add_track((29,41))
ct.axis(fc='none',ec='none')
ct.fill_between(pos2,np.where(dv>=0,dv,0),0,vmin=-mm,vmax=mm,color='#1f78b4')
ct.fill_between(pos2,np.where(dv<0,dv,0),0,vmin=-mm,vmax=mm,color='#fdbf6f')
fig=circos.plotfig(figsize=(9,9),dpi=250)
circos.text(f'{NOMBRE}\n{L:,} pb'.replace(',','.'),size=14,r=0)
H=[Patch(fc=COL_POS,label='CDS hebra + (anillo 1)'),Patch(fc=COL_NEG,label='CDS hebra - (anillo 2)')]
H+=[Patch(fc=col,label=cat) for cat,(col,ids) in BIOC.items()]
H+=[Patch(fc=c,label=f'R{n}: {tp} (antiSMASH)') for n,tp,s_,e_,c in BG]
H+=[Patch(fc='#d6604d',label='ARNr'),Patch(fc='#2c7fb8',label='ARNt'),Patch(fc='#33a02c',label='Sesgo GC +'),Patch(fc='#e31a1c',label='Sesgo GC -'),Patch(fc='#1f78b4',label='GC sobre el promedio'),Patch(fc='#fdbf6f',label='GC bajo el promedio'),Patch(fc='black',label='oriC (Bakta)')]
circos.ax.legend(handles=H,loc='upper center',bbox_to_anchor=(0.5,-0.08),ncol=3,fontsize=8.5,frameon=False)
fig.savefig(SALIDA+'.png',dpi=300,bbox_inches='tight')
fig.savefig(SALIDA+'.svg',bbox_inches='tight')
print(gc.mean())

print('Listo:',SALIDA+'.png')

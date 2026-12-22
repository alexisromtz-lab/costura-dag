#!/usr/bin/env python3
"""Corte 31a: cotas exactas para z(11,11;5,5) en B=1-Z y frontera w=21/22."""
import itertools, json, os, time
from collections import Counter
from datetime import datetime
HERE=os.path.dirname(os.path.abspath(__file__))
t0=time.time()
N=11;k=5;THR=N-k+1

def ok_rows(rowsets):
    for R in itertools.combinations(range(N),k):
        u=set()
        for i in R: u |= set(rowsets[i])
        if len(u)<THR: return False,len(u),R
    return True,None,None

# 1) perfiles necesarios por suma de 5 menores >=7
profs={}
for w in range(0,21):
    ps=[]
    for d in itertools.combinations_with_replacement(range(N+1),N):
        if sum(d)==w and sum(d[:k])>=THR: ps.append(d[::-1])
    if ps: profs[w]=ps
assert set(profs.keys())=={19,20}
assert len(profs[19])==2 and len(profs[20])==4
profiles_19=[list(p) for p in profs[19]]
profiles_20=[list(p) for p in profs[20]]

razones={
 19:[
  '(2,2,2,2,2,2,2,2,2,1,0): fila vacia + singleton + 3 aristas exige 5 soportes disjuntos (union=7); toda terna de las 9 aristas debe ser disjunta y ajena al singleton -> 9 aristas disjuntas + singleton =19 columnas >11',
  '(2,2,2,2,2,2,2,2,1,1,1): 2 aristas + 3 singletons exige 5 soportes disjuntos -> toda pareja de las 8 aristas es disjunta y ajena a los 3 singletons =16+3=19 columnas >11'
 ],
 20:[
  '(3,2,2,2,2,2,2,2,2,1,0): fila vacia + 3 aristas + singleton exige 3 aristas disjuntas y ajenas al singleton -> 8 aristas disjuntas + singleton =17 columnas >11',
  '(2,2,2,2,2,2,2,2,2,2,0): fila vacia + 4 aristas exige toda 4-tupla de aristas cubra >=7 vertices; ninguna componente puede tener 3 aristas conexas (cubren <=4 + 2 =6); componentes de <=2 aristas en 11 vertices dan <=7 aristas <10',
  '(3,2,2,2,2,2,2,2,1,1,1): 2 aristas + 3 singletons exige 5 soportes disjuntos -> 7 aristas disjuntas + 3 singletons =17 columnas >11',
  '(2,2,2,2,2,2,2,2,2,1,1): 3 aristas + 2 singletons exige toda 3-tupla de aristas cubra >=5 vertices (componentes <=2 aristas dan max 7 aristas en 11 vertices <9)'
 ]
}

# 2) testigo w=23 via busqueda local C (verificado aqui de forma independiente)
wit_masks=[0x0208,0x0103,0x0020,0x00c0,0x0108,0x0211,0x0150,0x0410,0x0402,0x0004,0x0081]
rowsets=[[j for j in range(N) if (m>>j)&1] for m in wit_masks]
assert sum(len(r) for r in rowsets)==23
assert len(rowsets)==N and all(r for r in rowsets)
ok,minu,bad=ok_rows(rowsets)
assert ok
assert sorted((len(r) for r in rowsets),reverse=True)==[3,3,3,2,2,2,2,2,2,1,1]
# matriz B y Z=1-B, cajas
B=[[1 if j in rowsets[i] else 0 for j in range(N)] for i in range(N)]
Z=[[1-B[i][j] for j in range(N)] for i in range(N)]
minbox=99
for R in itertools.combinations(range(N),k):
    for C in itertools.combinations(range(N),k):
        s=sum(Z[i][j] for i in R for j in C)
        if s<minbox: minbox=s
assert minbox>=1

out={
 'corte':'31a','fecha':datetime.now().isoformat(timespec='seconds'),
 'problema':'z(11,11;5,5) = 121 - w, B=1-Z, toda 5-tupla de filas de B une >=7 columnas',
 'perfiles_necesarios_w_le_20':{
   'w<=18':'0 perfiles (suma de 5 menores >=7 y d5>=2 fuerza total >=19)',
   'w=19':{'num':len(profiles_19),'perfiles':profiles_19,'razon_imposibilidad':razones[19]},
   'w=20':{'num':len(profiles_20),'perfiles':profiles_20,'razones_imposibilidad':razones[20]}
 },
 'cota_inferior_zeros_B':21,
 'cota_superior_zeros_B_por_testigo':23,
 'testigo_w23':{
   'mascaras_hex':[f'{m:04x}' for m in wit_masks],
   'filas_sets':rowsets,
   'perfil_filas':sorted((len(r) for r in rowsets),reverse=True),
   'union_min_5_filas':minu,
   'min_unos_Z_caja_5x5':minbox,
   'verificado':True
 },
 'intervalo_z':{'min':121-23,'max':121-21,'cota':'98 <= z(11,11;5,5) <= 100'},
 'intervalo_tau_box':{'min':21,'max':23},
 'estado_w21_w22':'abierto: busqueda canonica en C truncada a 5M nodos por perfil no hallo testigos; annealing C (100M movimientos) no hallo; no es prueba de imposibilidad',
 'hipotesis':{
   'H31a':'z(11,11;5,5)=98 (tau_box=23) si se descartan los perfiles w=21 y w=22; la construccion w=23 sugiere que la frontera n=2k+1 vale 3k+8 para k=5 (y k=4 da 20=3*4+8) salvo el caso pequeno k=3 (16).'
 },
 'conclusiones':[
   'w=19 y w=20 son imposibles por argumentos de soportes/grados: 2*2+1 =21 zeros como minimo.',
   'Hay testigo explicito w=23 (perfil 3,3,3,2,2,2,2,2,2,1,1) con union minima 7; por tanto z(11,11;5,5)>=98.',
   'Queda 98<=z<=100; decidir w=21 y w=22 requiere buscar/descartar los 7 y 12 perfiles respectivamente.',
   'Patron conjetural para n=2k+1: tau_box(K_7^3)=16, tau_box(K_9^4)=20, tau_box(K_11^5) en {21,22,23}; si es 23 se alinea con 3k+8 para k>=4.'
 ],
 'tiempo_s':round(time.time()-t0,2)
}
with open(os.path.join(HERE,'corte_31a_z1111_5_5.json'),'w') as f:
    json.dump(out,f,indent=1,ensure_ascii=False)
print('perfiles',[(w,len(p)) for w,p in profs.items()])
print('testigo w23 ok min_union',minu,'minbox',minbox)
print('intervalo',out['intervalo_z'])

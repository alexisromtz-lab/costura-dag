#!/usr/bin/env python3
"""Corte 32a: z(11,11;5,5) exacto = 98 por descarte de w<=22 y testigo w=23."""
import itertools, json, os, time
from collections import Counter
from datetime import datetime
HERE=os.path.dirname(os.path.abspath(__file__))
t0=time.time()
N=11;k=5;THR=7

def ok_rows(rowsets):
    for R in itertools.combinations(range(N),k):
        u=set()
        for i in R: u |= set(rowsets[i])
        if len(u)<THR: return False,len(u),R
    return True,None,None

profs={}
for w in range(0,23):
    ps=[]
    for d in itertools.combinations_with_replacement(range(N+1),N):
        if sum(d)==w and sum(d[:k])>=THR: ps.append(tuple(d[::-1]))
    if ps: profs[w]=sorted(set(ps))
assert set(profs.keys())=={19,20,21,22}
assert [len(profs[w]) for w in [19,20,21,22]]==[2,4,7,12]

razones={
19:[
 '2^9,1,0: vacia+singleton+3 aristas da suma 7 -> 5 soportes disjuntos; toda terna de las 9 aristas disjunta y ajena al singleton: 9*2+1=19>11',
 '2^8,1^3: 2 aristas+3 singletons da suma 7 -> toda pareja de las 8 aristas disjunta y ajena a los 3 singletons: 8*2+3=19>11'
],
20:[
 '3,2^8,1,0: vacia+singleton+3 aristas da suma 7 -> toda terna de las 8 aristas disjunta y ajena al singleton: 8*2+1=17>11',
 '2^10,0: vacia+4 aristas exige toda 4-tupla de aristas cubra >=7; no hay aristas repetidas (dos repetidas+2 aristas cubririan <=6) y sin 3 aristas conexas en una componente; componentes simples de <=2 aristas dan max 7 aristas <10',
 '3,2^7,1^3: 2 aristas+3 singletons da suma 7 -> 7 aristas disjuntas y ajenas a 3 singletons: 7*2+3=17>11',
 '2^9,1^2: 3 aristas+2 singletons obliga toda 3-tupla de aristas a cubrir >=5; sin aristas repetidas ni componente de 3 aristas conexas; max 7 aristas <9'
],
21:[
 '4,2^8,1,0: vacia+singleton+3 aristas da suma 7 -> toda terna de las 8 aristas disjunta y ajena al singleton: 8*2+1=17>11',
 '3,3,2^7,1,0: vacia+singleton+3 aristas -> toda terna de las 7 aristas disjunta y ajena al singleton: 7*2+1=15>11',
 '3,2^9,0: vacia+4 aristas cubre >=7; sin aristas repetidas (2 repetidas+2 aristas cubren <=6) ni componente de 3 aristas conexas; componentes simples de <=2 aristas dan max 7 aristas <9',
 '4,2^7,1^3: 2 aristas+3 singletons da suma 7 -> 7 aristas disjuntas y ajenas a 3 singletons: 7*2+3=17>11',
 '3,3,2^6,1^3: 2 aristas+3 singletons da suma 7 -> 6 aristas disjuntas y ajenas a 3 singletons: 6*2+3=15>11',
 '3,2^8,1^2: 3 aristas+2 singletons obliga toda 3-tupla de aristas a cubrir >=5; sin aristas repetidas ni componente de 3 aristas conexas; max 7 aristas <8',
 '2^10,1: 4 aristas+singleton exige toda 4-tupla de aristas >=6; aristas repetidas imposibles (dos repetidas+2 aristas forzarian 8 aristas disjuntas ajenas a la pareja: 18 columnas). Si hay 3 aristas conexas T, toda otra arista es disjunta de V(T), |V(T)|=4, el singleton queda fuera de todo, y las otras 7 aristas viven en 6 vertices con toda 4-tupla cubriendo los 6; cada vertice tendria grado >=4 -> 2*7>=24 imposible. Sin componente de 3 aristas conexas, max 7 aristas <10'
],
22:[
 '5,2^8,1,0: vacia+singleton+3 aristas da suma 7 -> 8 aristas disjuntas y ajenas al singleton: 17>11',
 '4,3,2^7,1,0: vacia+singleton+3 aristas da suma 7 -> 7 aristas disjuntas y ajenas al singleton: 15>11',
 '3,3,3,2^6,1,0: vacia+singleton+3 aristas da suma 7 -> 6 aristas disjuntas y ajenas al singleton: 13>11',
 '4,2^9,0: vacia+4 aristas cubre >=7; sin aristas repetidas ni componente de 3 aristas conexas; max 7 aristas <9',
 '3,3,2^8,0: vacia+4 aristas cubre >=7; sin aristas repetidas ni componente de 3 aristas conexas; max 7 aristas <8',
 '5,2^7,1^3: 2 aristas+3 singletons da suma 7 -> 7 aristas disjuntas y ajenas a 3 singletons: 17>11',
 '4,3,2^6,1^3: 2 aristas+3 singletons da suma 7 -> 6 aristas disjuntas y ajenas a 3 singletons: 15>11',
 '3,3,3,2^5,1^3: 2 aristas+3 singletons da suma 7 -> 5 aristas disjuntas y ajenas a 3 singletons: 13>11',
 '4,2^8,1^2: 3 aristas+2 singletons obliga toda 3-tupla de aristas a cubrir >=5; sin repetidas ni componente de 3 aristas conexas; max 7 aristas <8',
 '3,3,2^7,1^2: 3 aristas+2 singletons obliga toda 3-tupla de aristas a cubrir >=5; grafo simple de 7 aristas tiene como unica posibilidad 3 P3 + K2 (11 vertices); las 3 aristas P3_i+K2 cubren 5 vertices y los 2 singletons deben evitar P3_i+K2 para cada i -> interseccion de complements vacia',
 '3,2^9,1: 4 aristas+singleton cubre >=6; sin aristas repetidas (dos repetidas+2 aristas forzarian 7 aristas disjuntas ajenas a la pareja: 16 columnas). Si hay 3 aristas conexas T, las otras 6 son disjuntas de V(T), |V(T)|=4, el singleton es columna inutil, y las 6 aristas restantes viven en 6 vertices con toda 4-tupla cubriendo los 6; cada vertice grado >=3 -> 2*6>=18 imposible. Sin componente de 3 aristas conexas, max 7 aristas <9',
 '2^11: toda 5-tupla de aristas cubre >=7. Una arista no puede repetirse 3 veces; dos soportes repetidos son imposibles (2+2 copias+1 arista cubre <=6). Sin repeticiones: grafo simple de 11 aristas; toda componente tiene <=4 aristas (5 aristas conexas cubren <=6) y una componente de 4 aristas debe tener 5 vertices (si no, 4+1 arista cubre <=6); particiones de 11 con partes <=4 y minimos (4:5, 3:3, 2:3, 1:2) dan >=12 vertices salvo ninguna <=11. Con una arista repetida (grafo simple H de 10 aristas): toda componente <=4 aristas y 4 aristas exigen 5 vertices; las unicas particiones con <=11 vertices son 4+3+3 (arbol5v + 2 triangulos) o 3+3+3+1 (3 triangulos + arista), ambas violan 5 aristas (3 aristas de un triangulo + 2 de otro cubren 6<7)'
 ]
}

# emparejar razones por perfil
razones_por_perfil={}
for w,rs in razones.items():
    assert len(rs)==len(profs[w]),(w,len(rs),len(profs[w]))
    for p,r in zip(profs[w],rs):
        razones_por_perfil[f'w={w}:'+','.join(map(str,p))]=r

assert all(len(profs[w][i])==N for w in profs for i in range(len(profs[w])))

# testigo w=23
wit_masks=[0x0208,0x0103,0x0020,0x00c0,0x0108,0x0211,0x0150,0x0410,0x0402,0x0004,0x0081]
rowsets=[[j for j in range(N) if (m>>j)&1] for m in wit_masks]
assert sum(len(r) for r in rowsets)==23
ok,minu,bad=ok_rows(rowsets); assert ok
B=[[1 if j in rowsets[i] else 0 for j in range(N)] for i in range(N)]
Z=[[1-B[i][j] for j in range(N)] for i in range(N)]
minbox=min(sum(Z[i][j] for i in R for j in C)
           for R in itertools.combinations(range(N),k)
           for C in itertools.combinations(range(N),k))
assert minbox>=1
assert sorted((len(r) for r in rowsets),reverse=True)==[3,3,3,2,2,2,2,2,2,1,1]

out={
 'corte':'32a','fecha':datetime.now().isoformat(timespec='seconds'),
 'problema':'z(11,11;5,5) = 121 - w, B=1-Z, toda 5-tupla de filas de B une >=7 columnas',
 'perfiles_w_le_22':{str(w):{'num':len(profs[w]),'perfiles':[list(p) for p in profs[w]]} for w in [19,20,21,22]},
 'obstrucciones':razones_por_perfil,
 'cota_inferior_w':23,
 'testigo_w23':{'mascaras_hex':[f'{m:04x}' for m in wit_masks],
                'filas_sets':rowsets,
                'perfil_filas':sorted((len(r) for r in rowsets),reverse=True),
                'union_min_5_filas':7,
                'min_unos_Z_caja_5x5':minbox},
 'exacto':{'tau_box_K11_5':23,'z_11_11_5_5':121-23},
 'hipotesis_H32a':{
   'formula_frontera_n_2k_mas_1':'tau_box(K_{2k+1}^k)=3k+8 y z(2k+1,2k+1;k,k)=4k^2+k-7 para k>=4',
   'datos':'k=4 (n=9): tau=20,z=61; k=5 (n=11): tau=23,z=98; k=3 (n=7) es excepcion: tau=16,z=33 frente a 17,32'
 },
 'conclusiones':[
   'Los 25 perfiles necesarios con w<=22 (2 de w19,4 de w20,7 de w21,12 de w22) son imposibles; luego w>=23.',
   'El testigo w=23 verifica w<=23 y por tanto tau_box(K_11^5)=23, z(11,11;5,5)=98 exacto.',
   'Se confirma H31a y se alinea la frontera n=2k+1 con 3k+8 para k=4,5; falta probar el caso general o encontrar la primera excepcion k>=6.'
 ],
 'tiempo_s':round(time.time()-t0,2)
}
with open(os.path.join(HERE,'corte_32a_z1111_5_5_exacta.json'),'w') as f:
    json.dump(out,f,indent=1,ensure_ascii=False)
print('perfiles',[(w,len(profs[w])) for w in [19,20,21,22]])
print('exacto',out['exacto'],'testigo minbox',minbox)

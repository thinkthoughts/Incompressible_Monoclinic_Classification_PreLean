"""Rebuild exact source ranges and cross-check proposed interfaces."""
import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

BASE = 'ad1b2a08ae97b99386fe137b9d7bff0e97853fe7'
ISO = '76f75b69257bdc3b878538a48830ebb1684445502279cebb188b507eaa7bddfc'
inputs = {}


def source(path):
    data = subprocess.check_output(['git', 'show', BASE + ':' + path])
    inputs[path] = hashlib.sha256(data).hexdigest()
    return data.decode()


def require(ok, why):
    if not ok:
        raise ValueError(why)


def register(name):
    return list(csv.reader(source('docs/registers/'+name+'.tsv').splitlines(), delimiter='\t'))[1:]


def span(name, lo, hi):
    path = 'paper/sections/' + name + '.tex'
    body = ''.join(source(path).splitlines(True)[lo-1:hi])
    return dict(path=path, first=lo, last=hi, tex=body,
                sha256=hashlib.sha256(body.encode()).hexdigest())


a, b, f = '02a_fortyfour', '02b_classification', '05_frame'
ranges = {'fortyfour':(a,12,14), 'atlas':(b,260,262), 'rigid':(f,291,303),
          'tab:atlas':(b,263,277), 'sec:maps':(b,7,37), 'tab:families':(b,16,27),
          'tab:fortyfour':(a,16,26), 'forms':(a,5,10), 'layouts':(b,41,54),
          'shared':('atlas_rows',1,15), 'opening':(f,76,83)}
blocks = {key:span(*args) for key,args in ranges.items()}
index = {r[0]:r for r in register('current_statements')}
for key, number, page in [('fortyfour','11.2',31),('atlas','14.1',50),('rigid','28.1',82),
                          ('tab:atlas','10',50),('sec:maps','12',35),
                          ('tab:families','7',35),('tab:fortyfour','6',31)]:
    data = blocks[key]
    require(index[key][1:5] == [data['path'][6:],str(data['first']),number,str(page)],key)
    require('{'+key+'}' in data['tex'],key)
    data.update(address=number,page=page)

require(r'\input{sections/atlas_rows}' in source('paper/preamble.tex'), 'shared rows')
shared = blocks['shared']['tex'].splitlines()[1:-1]
rigid = span(b,266,269)['tex'].rstrip()[:-1]
expanded = '\n'.join(shared).replace(r'\AtlasRigidRows',rigid)
rows = [line.split('&') for line in expanded.splitlines() if '&' in line]
expected = ['Uniform','P','R','Q','P','R','Q','P','R','R','None','Q','R']
require([row[1].strip() for row in rows] == expected,'Table 10 layout order')
family = ''
atlas = []
for row in rows:
    require(len(row)==5,'atlas columns')
    family = row[0].strip() or family
    atlas.append([family]+[cell.strip() for cell in row[1:]])
require([r[0][3] for r in atlas]==list('0000000123455'),'families')

# Table 6. Independent integer coefficient vectors in manuscript order.
class Form(tuple):
    def __add__(self, other):
        return Form(x+y for x,y in zip(self,other))

    def __sub__(self, other):
        return Form(x-y for x,y in zip(self,other))


basis = [Form(int(i==j) for i in range(8)) for j in range(8)]
s,t,i,j,k,l,K,n = basis
H,U,L = i-k,i+k,s+j
paired = [H,K,H+K,H-K,s,s+H,s-H,s+K,s-K,s+H+K]
for z in (s+U,s+U+U+n):
    paired.extend([z,z+H,z+K])
paired.extend([L,L+H])
laws = [[1,*d] for d in basis[:-1]] + [[m,*d] for d in paired for m in (2,3)]
laws.append([2,*(s+U+U+U+n+n+n)])
table = list(csv.reader(source('research/laws44.tsv').splitlines(),delimiter='\t'))
require(table[0]=='degree y1 y2 y4 y5 y6 y7 y8 y9'.split(),'variables')
require(sorted(laws)==sorted([list(map(int,r)) for r in table[1:]]),'law coefficients')
require(len(set(map(tuple,laws)))==44,'distinct law records')

plan = {r[0]:r for r in register('declaration_plan')}
graph = {k:r[5].split() for k,r in plan.items()}


def ancestors(key, stack=()):
    require(key in graph and key not in stack,key)
    return {key}.union(*(ancestors(v,stack+(key,)) for v in graph[key]))


for name, key in [('restore','atlas'),('frames','rigid'),('laws44','fortyfour'),('isotropic','sec:maps')]:
    require(plan[name][1]==key and plan[name][2]==blocks[key]['address'],name)
    ancestors(name)
require({'dimension','isotropic','frames','laws44'} <= ancestors('restore'),'assembly')
require('isotropic' not in ancestors('laws44'),'independence')
require(any(r[0]=='iso' and r[5]=='SHA256 '+ISO for r in register('citation_evidence')),'iso digest')
for name in ['02_foundations','03_tests','04_families','06_geometry','07_algebra','08_assembly']:
    source('paper/sections/'+name+'.tex')
source('paper/references.tex')
result = dict(baseline=BASE, imported_pdf_sha256=ISO, inputs=inputs, sources=blocks,
              table10=atlas, law_columns=table[0], laws=laws, proposed_dependencies=graph)
data = json.dumps(result,indent=2,ensure_ascii=False)+'\n'
if sys.argv[1:] == ['--write']:
    Path('freeze.json').write_text(data)
else:
    require(Path('freeze.json').read_text()==data,'snapshot drift')
print('PASS 3 theorems, Section 12, 13 Table 10 rows, 44 laws,',len(graph),'proposed interfaces')

#!/usr/bin/env python3
"""Independently reconstruct inherited boxes, predictor bounds, root inclusion,
contraction, classification and exact partition from exported tree and ledger.
No imports from the production comparator; uses the separate interval auditor.
"""
from audit_krawczyk import Q,ETA,BOUNDS,iv,add,sub,mul,absmax,matinv,prodmat,jury,exact_G_interval,dyadic_opt_h,hessian_bound
from pathlib import Path
import csv,json,argparse

def audit(stem,root):
    res=json.loads((root/f'{stem}.json').read_text()); name=res['benchmark'];mode=res['mode'];records=json.loads((root/f'{stem}_tree.json').read_text())
    alpha=Q(res["regularity_factor"]);assert alpha>=1
    obs={}
    with (root/f'{stem}_measurements.csv').open() as f:
        for row in csv.DictReader(f):
            p=Q(row['x']),Q(row['y']); z=Q(row['z1']),Q(row['z2']);assert p not in obs;obs[p]=z
    for p,z in obs.items():
        e=exact_G_interval(name,*p);assert all(z[i]-ETA<=e[i][0]<=e[i][1]<=z[i]+ETA for i in range(2)),p
    x0,x1,y0,y1=BOUNDS[name];used={(x0,y0),(x0,y1),(x1,y0),(x1,y1)};assert used<=obs.keys()
    boxes=[];js=[];children={};leaves=[];root_types=[];preds=[];fresh=0;unresolved=0
    for idx,row in enumerate(records):
        X=tuple(map(Q,row['box']));parent=row['parent'];a,b,d,e=X;c=((a+b)/2,(d+e)/2);rx=(b-a)/2;ry=(e-d)/2;r=(rx,ry)
        assert row['id']==idx and a<b and d<e
        if idx==0:assert parent is None and X==BOUNDS[name] and row['depth']==0 and row['fresh'];J=None
        else:
            assert 0<=parent<idx and records[parent]['status']=='split' and row['depth']==records[parent]['depth']+1
            children.setdefault(parent,[]).append(X);J=js[parent]
        z=obs[c];used.add(c)
        if row['fresh']:
            fresh+=1;M=alpha*(Q(14,5) if name=='henon' else hessian_bound(X,nsub=2,bits=24))
            new=[[None]*2 for _ in range(2)]
            for j in range(2):
                h=dyadic_opt_h(M,r[j]);pm=list(c);pp=list(c);pm[j]-=h;pp[j]+=h;pm,pp=tuple(pm),tuple(pp);used.update((pm,pp))
                rad=M*(h/2+max(r))+ETA/h
                for i in range(2):
                    v=(obs[pp][i]-obs[pm][i])/(2*h);lo,hi=v-rad,v+rad
                    if J is not None:lo=max(lo,J[i][j][0]);hi=min(hi,J[i][j][1])
                    assert lo<=hi;new[i][j]=(lo,hi)
            J=new
        assert J is not None and J==[[tuple(map(Q,v)) for v in line] for line in row['J']]
        js.append(J);boxes.append(X)
        D=[[(a+b)/2 for a,b in line] for line in J]
        pred=ETA+max(sum((J[i][j][1]-J[i][j][0])*r[j]/2 for j in range(2)) for i in range(2));assert pred==Q(row['pred'])
        if row['status']=='split':continue
        leaves.append(X);preds.append(pred)
        if mode=='joint' and row['status']!='unresolved':assert pred<=Q(3,10)
        Gc=[(v-ETA,v+ETA) for v in z];Gr=[]
        for i in range(2):
            t=Gc[i]
            for j in range(2):t=add(t,mul(J[i][j],(-r[j],r[j])))
            Gr.append(t)
        if row['status']=='excluded':assert any(lo>0 or hi<0 for lo,hi in Gr)
        elif row['status']=='root':
            C=matinv(D);assert C is not None;CJ=prodmat(C,J);A=[[sub(iv(i==j),CJ[i][j]) for j in range(2)] for i in range(2)]
            norm=max(sum(absmax(v) for v in line) for line in A);assert norm<1 and norm==Q(row['norm'])
            K=[]
            for i in range(2):
                t=iv(c[i])
                for j in range(2):t=sub(t,mul(iv(C[i][j]),Gc[j]))
                for j in range(2):t=add(t,mul(A[i][j],(-r[j],r[j])))
                K.append(t)
            assert a<K[0][0]<=K[0][1]<b and d<K[1][0]<=K[1][1]<e
            assert K==[tuple(map(Q,v)) for v in row['K']]
            typ=jury([v for line in J for v in line]);assert typ and typ==row['type']
            if typ=='saddle':
                jm=sub(mul(J[0][0],J[1][1]),mul(J[0][1],J[1][0]));typ='saddle_positive' if jm[1]<0 else 'saddle_negative';assert jm[1]<0 or jm[0]>0
            root_types.append(typ)
        elif row['status']=='unresolved':
            unresolved+=1
            assert row['depth']==res['max_depth']
        else:raise AssertionError(('invalid leaf status',row))
    # Exact tree subdivision proves coverage, including all shared boundaries.
    for i,row in enumerate(records):
        a,b,d,e=boxes[i];m=(a+b)/2;n=(d+e)/2
        expected={(a,m,d,n),(m,b,d,n),(a,m,n,e),(m,b,n,e)}
        if row['status']=='split':assert len(children[i])==4 and set(children[i])==expected
        else:assert i not in children
    assert set(obs)==used and len(obs)==res['measurements'];assert len(leaves)==res['leaf_boxes'] and fresh==res['fresh_stencils'];assert len(root_types)==res['certified_roots'];assert root_types.count('sink')==res['stable_roots'];assert float(max(preds))==res['max_pred_radius'];assert unresolved==res['unresolved_boxes']
    return {'run':stem,'passed':True,'measurements':len(obs),'leaves':len(leaves),'tree_nodes':len(records),'fresh_stencils':fresh,'root_types':root_types,'max_pred_radius':float(max(preds)),'unresolved':unresolved,'regularity_factor':str(alpha),'complete':unresolved==0,'prediction_ok':max(preds)<=Q(3,10)}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=Path(__file__).resolve().parents[1]/'results');p.add_argument('--stem',action='append');a=p.parse_args();checks=[]
    stems=a.stem or [f'{b}_joint'+(f'_a{alpha}' if alpha!=1 else '') for b in ('henon','ikeda') for alpha in (1,2,4)]
    for stem in stems:
        r=audit(stem,a.out);checks.append(r);print(r,flush=True)
    (a.out/('audit.json' if not a.stem else f'audit_{stems[0]}.json')).write_text(json.dumps({'all_pass':True,'runs':checks},indent=2)+'\n')

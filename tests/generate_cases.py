"""Independent five-window oracle and reproducible synthetic unit fixtures (no dependencies)."""
import argparse,json,random,pathlib
N=25; K=5; dirs=((1,0),(0,1),(1,1),(1,-1))
windows=[tuple((x+i*dx,y+i*dy) for i in range(K)) for x in range(1,N+1) for y in range(1,N+1) for dx,dy in dirs if 1<=x+(K-1)*dx<=N and 1<=y+(K-1)*dy<=N]
def scan(b,p):
    win=False; moves=set()
    for w in windows:
        v=[b.get(s,0) for s in w]
        if v.count(p)==K: win=True
        elif v.count(p)==K-1 and v.count(0)==1: moves.add(w[v.index(0)])
    return win,moves

def place(b,p,origin,d,indices):
    x,y=origin; dx,dy=d
    for i in indices:
        s=x+i*dx,y+i*dy
        if not (1<=s[0]<=N and 1<=s[1]<=N) or s in b: return False
        b[s]=p
    return True

def generate(seed,count):
    rng=random.Random(seed); out=[]; seen=set(); tries=0
    kinds=['own_open_four','opponent_blocked_four','opponent_gap','own_gap','win_over_defense','opponent_double_endpoint','quiet_sparse']
    while len(out)<count and tries<count*30:
        tries+=1; kind=kinds[len(out)%len(kinds)]; p=1+len(out)%2; q=3-p; d=dirs[(len(out)//2)%4]; dx,dy=d
        # All origins valid for a 5-cell window, deliberately bias towards boundaries.
        valid=[(x,y) for x in range(1,N+1) for y in range(1,N+1) if 1<=x+4*dx<=N and 1<=y+4*dy<=N]
        edge=[s for s in valid if any(v in (1,N) for i in (0,4) for v in (s[0]+i*dx,s[1]+i*dy))]
        x,y=rng.choice(edge if len(out)%3==0 else valid); b={}
        who=p if kind.startswith('own') or kind=='win_over_defense' else q
        if kind!='quiet_sparse':
            gap=2 if kind.endswith('gap') else 4
            if not place(b,who,(x,y),d,[i for i in range(5) if i!=gap]): continue
            if kind=='opponent_blocked_four':
                s=x-dx,y-dy
                if 1<=s[0]<=N and 1<=s[1]<=N: b[s]=p
            if kind=='win_over_defense':
                e=rng.choice(dirs); u,v=rng.choice([(a,c) for a in range(6,19) for c in range(6,19)])
                if not place(b,q,(u,v),e,[0,1,2,3]): continue
        for _ in range(rng.randrange(0,12)):
            s=rng.randint(1,N),rng.randint(1,N)
            if s not in b: b[s]=rng.randint(1,2)
        wa,a=scan(b,p); wb,c=scan(b,q)
        if wa or wb: continue
        if kind=='win_over_defense' and not(a and c): continue
        if kind=='opponent_blocked_four' and (a or len(c)!=1): continue
        if kind=='opponent_double_endpoint' and (a or len(c)<2): continue
        if kind=='opponent_gap' and (a or len(c)!=1): continue
        if kind.startswith('own') and not a: continue
        if kind=='quiet_sparse' and (a or c): continue
        signature=(p,tuple(sorted(b.items())))
        if signature in seen: continue
        seen.add(signature)
        mode='win' if a else 'block' if len(c)==1 else 'legal_only'
        allowed=sorted(a if a else c if len(c)==1 else [])
        out.append(dict(id=f'{seed}-{len(out)+1:04d}',family=kind,player=p,lineLength=K,boardSize=N,stones=[[x,y,v] for (x,y),v in sorted(b.items())],ownWinningMoves=sorted(a),opponentWinningMoves=sorted(c),mode=mode,allowedMoves=allowed))
    if len(out)!=count: raise RuntimeError(f'generated {len(out)} / {count}')
    return out
if __name__=='__main__':
    a=argparse.ArgumentParser(); a.add_argument('--seed',type=int,default=20261209); a.add_argument('--count',type=int,default=420); a.add_argument('--output',default=str(pathlib.Path(__file__).with_name('tactical_cases.json'))); x=a.parse_args(); data=generate(x.seed,x.count); pathlib.Path(x.output).write_text(json.dumps(data,separators=(',',':'))); print('Generated',len(data),'cases')

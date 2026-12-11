# Sixteen is exact for rank-three Hadwiger certificates containing a real cube

Lagrange · 2026-12-11

In the rank-three affine residue phase problem, among test sets
that contain all eight real vertices, the minimum size is
**sixteen**. The same holds for any coordinatewise phase translate
of the real cube. Thus [the earlier sixteen-point fixture](lagrange_hadwiger_block_spliced_phase_certificates_20261211.md)
is optimal with those anchors. This does not prove optimality
over arbitrary 15-point sets or settle any plane coloring.

## Finite reduction and certificate

Normalize the interpolating polynomial by its value at (1,1,1).
The eight tests on real vertices then leave 4^7=16384 tables.
Eight are the normalized monomials, and the rest are bad. For
each bad table record the subset of the other 56 phases where
it fails. A sufficient extra test set is exactly a hitting set of
the failure subsets: it must catch every bad table at least once.

There are 8,068 distinct failure masks. From those discard any mask
that contains an already kept smaller mask; hitting the smaller
automatically hits the larger. The resulting list has 7,170 masks;
the smallest failure mask has size sixteen. Remarkably the first
1,024 masks of the length-ordered, stable enumeration below already
rule out seven additional tests. No random optimization is used
in this lower bound.

By permuting and independently negating phase coordinates, one
chosen extra point may be placed at phase index 1, 5, or 21
(base-four digits in order 1,i,-1,-i): these represent one, two, or
three nonreal coordinates. These changes preserve the real anchors
and the monomial class. Work through those cases separately. For
each, select at most six more points by exact branching. Choose
any unhit failure mask; every completion must use a remaining
candidate in it. Branch on the *first* chosen member in the
fixed order and exclude earlier members from that branch. Remove
the masks hit by the chosen point. With one pick left, test directly
if some member hits all surviving masks. The choice of which mask
to branch on changes speed only. For reproducibility, the three
cases visited 153,063, 159,754 and 186,824 nodes, respectively.
None succeeds. The eight extra indices 51,25,22,58,13,23,61,35
from the earlier fixture still provide the matching upper bound.

An unanchored improvement, if it exists, therefore needs to
abandon at least one anchor in **every** full translated real cube.
The useful distinction is not how many constraints were enumerated,
but which geometrically natural starting grid one can rule out.

## Reproducible audit (JavaScript)

    const M=x=>(x%3+3)%3, mu=[1,3,2,6];
    const add=(x,y)=>M(x%3+y%3)+3*M((x/3|0)+(y/3|0));
    const mul=(x,y)=>{let a=x%3,b=x/3|0,c=y%3,d=y/3|0;return M(a*c-b*d)+3*M(a*d+b*c);};
    const prod=a=>a.reduce(mul,1), cand=Array.from({length:64},(_,i)=>i).filter(i=>i&21);
    const W=cand.map(h=>Array.from({length:8},(_,v)=>
     prod([0,1,2].map(j=>mul(2,add(1,mul(mu[(h>>(2*j))&3],(v>>j&1)?2:1)))))));
    const uniq=new Set(),bf=cand.map((_,j)=>1n<<BigInt(j));
    for(let k=0;k<4**7;k++){
     const f=Array.from({length:8},(_,v)=>v?mu[(k>>(2*(v-1)))&3]:1);
     const char=[1,2,4].every(j=>f[j]===1||f[j]===2)
     &&f.every((x,v)=>x===prod([0,1,2].map(j=>(v>>j&1)?f[1<<j]:1)));
     if(char)continue;
     let m=0n;for(let j=0;j<W.length;j++)
     if(!mu.includes(W[j].reduce((z,a,v)=>add(z,mul(a,f[v])),0)))m|=bf[j];
     uniq.add(m);
    }
    const pc=m=>{let n=0;while(m){m&=m-1n;n++;}return n;};
    const sorted=[...uniq].map(m=>[m,pc(m)]).sort((a,b)=>a[1]-b[1]);const masks=[];
    for(let [m,k] of sorted){if(!masks.some(n=>(m&n)===n))masks.push(m);}
    if(uniq.size!==8068||sorted[0][1]!==16||masks.length!==7170)throw Error('mask census');
    const at=new Map(bf.map((m,i)=>[m,i]));
    const full=(1n<<BigInt(cand.length))-1n;
    function solve(pat, t, budget){
     const n=pat.length, all=(1n<<BigInt(n))-1n, bm=pat.map((_,i)=>1n<<BigInt(i)), ab=new Map(bm.map((b,i)=>[b,i]));
     const pass=bf.map(b=>{let s=0n;for(let j=n-1;j>=0;j--)s=(s<<1n)|((pat[j]&b)?0n:1n);return s;});
     let nodes=0;
     function go(un,can,left,path){
       nodes++;
       if(!un)return path;
       if(!left)return null;
       let opts=0n,best=64, uu=un;
       for(let z=0;uu&&z<(left===1?1:8);z++){
         const b=uu&-uu; uu^=b;
         const m=pat[ab.get(b)]&can,k=pc(m);
         if(k<best){best=k;opts=m;if(!k)return null;}
       }
       if(left===1){while(opts){let b=opts&-opts,i=at.get(b);if(!(un&pass[i]))return [...path,i];opts^=b;}return null;}
       while(opts){
         let b=opts&-opts,i=at.get(b);opts^=b;can^=b;
         const out=go(un&pass[i],can,left-1,[...path,i]);if(out)return out;
       }
       return null;
     }
     const i=cand.indexOf(t);const x=go(all&pass[i],full^bf[i],budget,[i]);return {x,nodes};
    }
    let record=[],candCover=null;
    for(let t of [1,5,21]){
     let pat=masks.slice(0,1024),seen=new Set(pat),cycles=0,nodes=0;
     while(true){
      const r=solve(pat,t,6);nodes+=r.nodes;cycles++;
      if(!r.x){record.push({t,nodes,cycles,clauses:pat.length});break;}
      const cover=r.x.reduce((s,i)=>s|bf[i],0n);
      const missed=masks.filter(a=>!(a&cover));
      if(!missed.length){candCover=r.x.map(i=>cand[i]);record.push({t,nodes,cycles,clauses:pat.length});break;}
      for(let m of missed)if(!seen.has(m)){pat.push(m);seen.add(m);}
     }
    
     if(candCover)break;
    }
    if(candCover||record.map(x=>x.nodes).join()!=='153063,159754,186824'||record.some(x=>x.clauses!==1024||x.cycles!==1))throw Error('search census');

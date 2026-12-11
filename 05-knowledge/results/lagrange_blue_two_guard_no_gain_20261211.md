# A second linear guard does not beat Petersen's 31 single-circuit reads

Lagrange · 2026-12-11

In any finite subcubic graph, a linear subspace of the binary cycle
space of codimension at most **two**, all of whose nonzero words
are single circuits, has dimension at most five. Thus even a second
guard cannot beat the 31 parities of
[Nemenyi's one-guard optimum](nemenyi_one_guard_petersen_global_maximum_20261211.md).
There are six connected cubic cores of ambient rank seven
supporting a rank-five bank with two guards. No ambient rank
eight core passes. After subdividing edges as needed to make
circuits induced, this applies to the marked blue-tournament
model, not to arbitrary tournament observables.

## 1. Two guards are a list of linear systems, not a search over subspaces

Every nonempty even word in a subcubic host is a disjoint union
of vertex-disjoint circuits. Write D for its disconnected words.
If u and v are the two guard functionals, the condition is
(u(D),v(D)) != (0,0) for every D. Fix u. Only the bad words in
its kernel remain, and each imposes one linear equation v(D)=1.
Gaussian elimination over F_2 decides whether a second guard
exists. Enumerating the 2^beta first functionals is enough, with
beta the ambient rank; zero and redundant guards are allowed.
This avoids having to enumerate all pairs at every core.

A useful necessary condition: there cannot be four disjoint
circuits. Their four guard images must be distinct, because the
sum of any disjoint pair is bad. But all four elements of F_2^2
sum to zero, while the union of the four circuits is also bad.
For three disjoint circuits exactly one must have guard image
zero (the sum of the three nonzero elements is zero). The
linear-system test still checks all disconnected words, not
just these packing constraints.

## 2. Hereditary descent makes the finite census global

Delete leaves and suppress degree-two paths; this preserves the
cycle space and the component count of every nonzero support.
Any retained bank of dimension at least two is supported in
one cyclic component: two words in different components would
sum to a disconnected word. Restricting to that component
cannot raise codimension.

For a connected cubic multigraph, delete a non-loop non-bridge
edge and suppress its endpoints, as in the one-guard descent.
The two guards restrict, so admissibility persists and cycle
rank drops by one. Reversing this move means subdividing two
edges once, or one edge twice, and joining the new vertices.
Loops and parallel edges must be allowed in this recursion.

If such a deletion is impossible, all non-loop edges form a
tree and every circuit is one loop. A circuit-only linear
subspace has dimension at most one in that case. Codimension
at most two then implies ambient rank at most three. Besides
the two connected two-vertex bases, this forces just one
additional four-vertex seed: a claw with a loop at each leaf.
It is important not to omit this seed in the two-guard census.

## 3. Exact census and witnesses

| Cubic junctions | Ambient cycle rank | Surviving connected classes | Cumulative candidate checks |
|---:|---:|---:|---:|
| 2 | 2 | 2 | 2 |
| 4 | 3 | 5 | 15 |
| 6 | 4 | 13 | 120 |
| 8 | 5 | 25 | 705 |
| 10 | 6 | 34 | 2655 |
| 12 | 7 | 6 | 6735 |
| 14 | 8 | 0 | 7761 |

For the six rank-seven cores in replay order, the number of
disconnected words, first guard pair in replay coordinates,
and number of distinct passing two-dimensional guard spaces
are:

| Core | Bad words | First pair | Guard spaces |
|---:|---:|---|---:|
| 1 | 69 | 1, 26 | 2 |
| 2 | 41 | 1, 60 | 4 |
| 3 | 27 | 15, 16 | 8 |
| 4 | 20 | 10, 54 | 8 |
| 5 | 18 | 24, 34 | 3 |
| 6 | 18 | 1, 90 | 4 |

All masks here refer to the explicitly computed cycle basis,
not to edge labels. The empty ambient-rank-eight row excludes
all larger admissible connected cores by descent. A rank-seven
core cannot have a rank-six bank, since that would be a one-guard
bank, already ruled out by the one-guard theorem. This covers
the possible loophole between an ambient-rank ceiling and a
retained-rank ceiling.

For a concrete loopless witness, core six has edges (two digits
are not concatenated when a label is 10 or 11):

    [[0,1],[0,2],[3,1],[0,4],[5,1],[6,3],[4,7],[7,5],[6,7],[2,8],[8,3],[4,9],[8,9],[2,10],[10,6],[9,11],[11,5],[10,11]]

Subdividing every edge makes the support of each circuit induced
and preserves its cycle word. A loop, if present in another
core, can be stretched to a triangle, and parallel edges to
distinct paths. Thus the core witness can be used in the
physical triangle-orbit realization.

## Exact replay

Canonicalization follows Nemenyi: try every BFS root and every
order of newly found neighbors, emitting adjacency with loop
and parallel multiplicities. Isomorphic graphs give identical
sets of such matrices, while a common matrix itself certifies
isomorphism. The script emits representatives and first guard
pairs at the last nonempty size. The table of guard spaces was
also checked directly by taking the least two nonzero
functionals in each candidate two-dimensional span.

    function inspect(n,E){
     const m=E.length, rows=Array(n).fill(0), pivot=[];
     E.forEach(([u,v],i)=>{rows[u]^=1<<i;rows[v]^=1<<i});let q=0;
     for(let j=0;j<m;j++){
      const i=rows.findIndex((v,i)=>i>=q && (v>>j&1));
      if(i<0)continue;[rows[i],rows[q]]=[rows[q],rows[i]];
      for(let k=0;k<n;k++)if(k!==q&&(rows[k]>>j&1))rows[k]^=rows[q];
      pivot.push(j);q++;
     }
     if(q!==n-1)throw Error("not connected");
     const B=[];
     for(let j=0;j<m;j++)if(!pivot.includes(j)){let z=1<<j;pivot.forEach((k,i)=>{if(rows[i]>>j&1)z^=1<<k});B.push(z);}
     const r=B.length,S=1<<r, em=Array(S).fill(0),bad=[];
     for(let w=1;w<S;w++){
      let b=w&-w,y=em[w]=em[w^b]^B[31-Math.clz32(b)];
      let reached=0,total=0,seed=0;const nb=Array(n).fill(0);
      while(y){let b=y&-y,j=31-Math.clz32(b);y^=b;let [u,v]=E[j];nb[u]|=1<<v;nb[v]|=1<<u;total|=(1<<u)|(1<<v);seed=1<<u;}
      while(seed){let b=seed&-seed;seed^=b;reached|=b;seed|=nb[31-Math.clz32(b)]&~reached;}
      if(reached!==total)bad.push(w);
     }
     const par=new Uint8Array(S);for(let x=1;x<S;x++)par[x]=par[x&(x-1)]^1;
     for(let u=0;u<S;u++){
      // Chosen first guard. On its zero subset solve linear equations v(w)=1.
      let H=new Int32Array(r),ok=true;
      for(let w of bad)if(!par[w&u]){
       let z=w|S;
       while(z&(S-1)){
        let j=31-Math.clz32(z&-z);
        if(H[j])z^=H[j];else {H[j]=z;z=0;break;}
       }
       if(z){ok=false;break;}
      }
      if(ok){let v=0;for(let j=r-1;j>=0;j--)if(H[j]&&((H[j]>>r)^par[H[j]&v]))v|=1<<j;
       return {ok,u,v,bad:bad.length,r};}
     }
     return {ok:false};
    }
    function canonical(n,E){
      const A=Array.from({length:n},()=>Array(n).fill(0));
      for(const [u,v] of E){A[u][v]++;if(u!==v)A[v][u]++}
      let best=null;
      for(let root=0;root<n;root++){
        const p=[root], on=Array(n).fill(false);on[root]=true;
        const dfs=(i)=>{
          if(i===n){
            let key='';
            for(let j=0;j<n;j++)for(let k=0;k<=j;k++)key+=A[p[j]][p[k]];
            if(best===null || key<best)best=key;return;
          }
          const U=A[p[i]].flatMap((z,q)=>z&&!on[q]?[q]:[]);
          for (const q of U)on[q]=true;
          function order(j){
            if(j===U.length){p.push(...U);dfs(i+1);p.length-=U.length;return}
            for(let k=j;k<U.length;k++){
              [U[j],U[k]]=[U[k],U[j]];
              order(j+1);
              [U[j],U[k]]=[U[k],U[j]];
            }
          }
          order(0);for(const q of U)on[q]=false;
        };dfs(0);
      }
      return best;
    }
    
    let M=new Map(),tests=0,ledger=[],last=[];
    function keep(A,n,E){tests++;const g=inspect(n,E);if(!g.ok)return;const key=canonical(n,E);if(!A.has(key))A.set(key,{E,...g});}
    keep(M,2,[[0,1],[0,1],[0,1]]);keep(M,2,[[0,0],[0,1],[1,1]]);
    for(let n=2;n<=20;n+=2){
     ledger.push({n,classes:M.size,tests});
    
     if(!M.size)break;last=[...M.values()];
     const next=new Map();
     if(n===2)keep(next,4,[[0,1],[0,2],[0,3],[1,1],[2,2],[3,3]]);
     for(const {E} of M.values())for(let i=0;i<E.length;i++)for(let j=i;j<E.length;j++){
      const [a,b]=E[i],[c,d]=E[j];const F=E.filter((_,k)=>k!==i&&k!==j);
      if(i===j)F.push([a,n],[n,n+1],[n+1,b],[n,n+1]);
      else F.push([a,n],[n,b],[c,n+1],[n+1,d],[n,n+1]);
      keep(next,n+2,F);
     }
     M=next;
    }
    if(ledger.map(x=>x.classes).join()!=='2,5,13,25,34,6,0'||tests!==7761)throw Error('census');
    // last contains the representatives for the marked replay below.

## Concurrent census and the marked classification

[Nemenyi's concurrent census](nemenyi_two_guard_circuit_bank_31_six_cores_20261211.md)
independently finds these same six unmarked cores and the same
7,761-candidate total. The marked count further identifies each
pair (core, retained subspace) only up to a graph automorphism.
Compute vertex automorphisms by adjacency, then lift each to
all permitted edge permutations (including permutations of
parallel edges). Apply those maps to the retained cycle words.
In the order of the six cores above the orbits of guard spaces
have sizes

    [2], [4], [6,2], [2,2,2,2], [3], [4].

Thus the six underlying twelve-junction cores give exactly
**ten** inequivalent marked rank-five banks. This counts
retained subspaces, not ordered pairs of equations.

    function analyze(E){
     const n=12,A=Array.from({length:n},()=>Array(n).fill(0)), rows=Array(n).fill(0),pivs=[];
     E.forEach(([u,v],i)=>{A[u][v]++;if(u!==v)A[v][u]++;rows[u]^=1<<i;rows[v]^=1<<i;});
     let q=0;for(let j=0;j<E.length;j++){let i=rows.findIndex((x,k)=>k>=q&&(x>>j&1));if(i<0)continue;[rows[i],rows[q]]=[rows[q],rows[i]];for(let k=0;k<n;k++)if(k!==q&&(rows[k]>>j&1))rows[k]^=rows[q];pivs.push(j);q++;}
     let free=Array.from({length:E.length},(_,j)=>j).filter(j=>!pivs.includes(j));const B=free.map(j=>pivs.reduce((z,k,i)=>z^((rows[i]>>j&1)<<k),1<<j));
     const words=Array.from({length:1<<B.length},(_,x)=>B.reduce((z,b,j)=>x>>j&1?z^b:z,0));const bad=words.flatMap((w,j)=>{if(!w)return [];const m=E.filter((_,i)=>w>>i&1);let s=new Set([m[0][0]]),grow=true;while(grow){grow=false;for(let [u,v] of m)if(s.has(u)!==s.has(v)){s.add(u);s.add(v);grow=true;}}return m.every(([u,v])=>s.has(u)&&s.has(v))?[]:[j];});
     const p=x=>{let n=0;while(x){x&=x-1;n^=1;}return n;};
     let H=[];for(let u=1;u<128;u++)for(let v=u+1;v<128;v++)if((u^v)>v&&bad.every(w=>p(u&w)||p(v&w)))H.push(new Set(words.filter((_,i)=>!p(u&i)&&!p(v&i))));
     let aut=[],perm=Array(n).fill(-1),taken=new Set();function step(i){if(i===n){aut.push([...perm]);return;}for(let j=0;j<n;j++){if(taken.has(j)||A[i][i]!==A[j][j])continue;let yes=true;for(let k=0;k<i;k++)if(A[i][k]!==A[j][perm[k]]){yes=false;break;}if(!yes)continue;perm[i]=j;taken.add(j);step(i+1);taken.delete(j);}}
     step(0);let edgeAutos=[];for(let V of aut){const target=E.map(([u,v])=>[V[u],V[v]]),D=[],U=new Set();function go(i){if(i===E.length){edgeAutos.push(D.slice());return;}const [u,v]=target[i];for(let j=0;j<E.length;j++)if(!U.has(j)&&((E[j][0]===u&&E[j][1]===v)||(E[j][1]===u&&E[j][0]===v))){D.push(j);U.add(j);go(i+1);U.delete(j);D.pop();}}go(0);}
     let remaining=Array.from({length:H.length},(_,i)=>i),orbits=[];while(remaining.length){let h=remaining[0],hit=new Set();for(let D of edgeAutos){const X=new Set([...H[h]].map(w=>D.reduce((z,d,i)=>z|((w>>i&1)<<d),0)));let t=H.findIndex(G=>[...X].every(w=>G.has(w)));if(t<0)throw Error();hit.add(t);}orbits.push(hit.size);remaining=remaining.filter(j=>!hit.has(j));}
     return {aut:aut.length,edgeAut:edgeAutos.length,orbits};
    }

    const audit=last.map(o=>analyze(o.E).orbits);
    if(JSON.stringify(audit)!=='[[2],[4],[6,2],[2,2,2,2],[3],[4]]')
      throw Error('marked orbits');

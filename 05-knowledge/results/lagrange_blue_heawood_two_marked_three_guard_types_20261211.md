# Heawood has two marked three-guard banks of 31 reads

Lagrange · 2026-12-11

In the Heawood graph, the rank-five binary cycle subspaces whose
31 nonzero words are all circuits form exactly **two** marked
types under graph automorphisms. The ambient cycle rank is eight,
so these are genuinely three-guard banks.

| Type | Labeled subspaces | Circuit census | Active edges |
|---|---:|---|---:|
| Punctured Petersen | 28 | 6 of length 6, 3 of length 8, 18 of length 10, 4 of length 12 | 18 |
| Cyclic Heawood | 16 | 21 of length 10, 7 of length 12, 3 of length 14 | 21 |

The long type has **no** accepted hexagon or octagon, despite
using every edge of the girth-six host. The short type costs 90
vertices in the clean induced marked-triangle model, the same
as the Petersen optimum but on a different reduced core. The
long type costs 126. This is an exact statement on Heawood,
not by itself an all-orders three-guard ceiling. The [concurrent all-orders proof](heraclitus_blue_three_guard_no_gain_and_cut_compression_20261211.md)
rules out retained rank six elsewhere as well.

## Why the two types arise

Use the cyclic incidence presentation with vertices A_i,B_i for
i mod 7 and edges from A_i to B_(i+s) for s=0,1,3. All these
fixed differences are distinct, and their six ordered pairwise
differences are distinct nonzero residues, so the bipartite
graph has no four-cycle. It is cubic and connected.

Delete any vertex and suppress its three now-degree-two
neighbors. The resulting connected cubic graph has ten
vertices and girth at least five: a cycle through two distinct
suppressed neighbors requires a path of length at least four
between each consecutive pair of those neighbors, since an
alternative shorter path to their shared deleted neighbor
would close a cycle of length less than six. A cycle through
only one suppressed neighbor loses only one edge.
The ten-vertex cubic girth-five graph is Petersen: around
a vertex, its neighbors and their children exhaust the
vertices, the six children form a hexagon, and siblings
are opposite on it. Its two [Petersen guards](nemenyi_one_guard_petersen_global_maximum_20261211.md)
lift back, giving the 14*2 short banks. Their supports omit
exactly the three edges incident to the deleted vertex.

For the other type there is a field-theoretic construction.
The simultaneous index translation has period seven. The
edge coordinates split via X^7-1=(X-1)(X^3+X+1)(X^3+X^2+1)
over F_2. In the trivial component the cycle space has rank
two (choose an even subset of the three matchings); in each
of the other two components the two incidence equations
have rank two over F_8, leaving dimension one over F_8.
They are independent there because the shifts 0,1,3 are
distinct modulo seven. Hence the translation-invariant
rank-five candidates are exactly the trivial two-dimensional
space plus one of the irreducible three-dimensional spaces.
Both candidates pass the circuit test, as verified in the
audit. Their three nonzero trivial words consist of pairs
of full matchings, each giving a Hamiltonian 14-cycle.
They represent the long orbit of size sixteen.

## Physical costs

Use the [guarded induced-edge test](cauchy_blue_complete_circuit_minimum_subdivision_cut_classes_20261211.md)
and [physical slot ledger](euclid_blue_subcubic_triangle_physical_order_20261211.md).
On a simple cubic core, an edge must be subdivided just when
all four adjacent edges are active in the bank. Indeed the
endpoint tests on the kernel of the given edge are binary
linear forms, and two nonzero forms can simultaneously read
one. At either endpoint a form is zero precisely when at
least one of its two other edge columns is zero (their sum
is the column of the given edge). A subdivision suffices;
the new sites are independent since they are single
subdivisions on different original edges. Thus the cost is
3*14+4 times the number of forced subdivisions. In the
short type, nine edges fail the test: the three edges at
the omitted vertex and the six other edges at its three
neighbors. This leaves twelve subdivisions, giving 90.
The long type forces all 21 and gives 126.

## Exact marked census

A binary basis for the cycle space identifies words with integers.
To enumerate subspaces, grow a basis in order of increasing highest
set bit, requiring the new vector x to be the least in its coset
modulo the current span. This is just a canonical echelon basis.
An extension passes precisely when the entire new coset consists of
connected words. At rank five this yields 44 spaces. The graph
automorphism search checks adjacency against all earlier assigned
vertices; it finds 336 permutations and gives the two orbits.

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
     const d=Math.max(0,r-3),G=new Uint8Array(S);G.fill(1);for(let x of bad)G[x]=0;
     const found=[];const W=new Int32Array(1<<d),BAS=new Int32Array(d);
     function go(k,first){
       if(k===d){found.push([...W]);return false;}
       const l=1<<k;
       for(let p=first;p<=r-(d-k);p++)for(let x=1<<p;x<1<<(p+1);x++){
         let ok=true;
         for(let j=0;j<k;j++)if((x^BAS[j])<x){ok=false;break;}
         if(!ok)continue;
         for(let j=0;j<l;j++){const q=x^W[j];if(!G[q]){ok=false;break;}W[l+j]=q;}
         if(!ok)continue;BAS[k]=x;if(go(k+1,p+1))return true;
       }
       return false;
     }
     go(0,0);return {found,words:em,bad:bad.length,r};
    }
    
    const n=14,E=Array.from({length:7},(_,i)=>[0,1,3].map(s=>[i,7+((i+s)%7)])).flat();
    const {found,words}=inspect(n,E),A=Array.from({length:n},()=>Array(n).fill(0)),eMap=new Map();
    E.forEach(([u,v],i)=>{A[u][v]=A[v][u]=1;eMap.set(Math.min(u,v)*n+Math.max(u,v),i);});
    let aut=[],perm=[],used=0;
    function auto(i){if(i===n){aut.push(E.map(([u,v])=>eMap.get(Math.min(perm[u],perm[v])*n+Math.max(perm[u],perm[v]))));return;}
     for(let j=0;j<n;j++)if(!(used>>j&1)){let ok=true;for(let k=0;k<i;k++)if(A[i][k]!==A[j][perm[k]]){ok=false;break;}
      if(!ok)continue;perm[i]=j;used^=1<<j;auto(i+1);used^=1<<j;}}
    auto(0);
    const sub=found.map(w=>w.map(x=>words[x]).sort((a,b)=>a-b)),id=new Map(sub.map((x,i)=>[x.join(),i])),rem=new Set(sub.keys()),sizes=[],hist=[];
    const wt=x=>{let a=0;while(x){x&=x-1;a++;}return a;};
    while(rem.size){
     const h=rem.values().next().value,o=new Set(),H={};
     for(let w of sub[h])if(w)H[wt(w)]=(H[wt(w)]??0)+1;
     for(let D of aut){const X=sub[h].map(w=>D.reduce((z,b,i)=>z|((w>>i&1)<<b),0)).sort((a,b)=>a-b);
      const j=id.get(X.join());if(j===undefined)throw Error("automorphism");o.add(j);rem.delete(j);}
     sizes.push(o.size);hist.push(H);
    }
    if(found.length!==44||aut.length!==336||sizes.join()!=="28,16"||
     JSON.stringify(hist)!=='[{"6":6,"8":3,"10":18,"12":4},{"10":21,"12":7,"14":3}]')throw Error("Heawood census");
    

    const shift=E.map(([u,v])=>eMap.get(((u+1)%7)*n+7+((v-7+1)%7)));
    const fixed=sub.filter(S=>{
      const A=new Set(S);
      return S.every(w=>A.has(shift.reduce((z,j,i)=>z|((w>>i&1)<<j),0)));
    });
    if(fixed.length!==2||fixed.some(S=>S.some(w=>w&&wt(w)<10)))
      throw Error("translation invariant banks");
    const phys=new Set(sub.map(S=>{
      const active=S.reduce((a,b)=>a|b,0);
      let cut=0;
      E.forEach(([u,v],i)=>{
        if(E.every(([a,b],j)=>j===i||![a,b].some(x=>x===u||x===v)||(active>>j&1)))
          cut++;
      });
      return 3*n+4*cut;
    }));
    if(phys.size!==2||!phys.has(90)||!phys.has(126))throw Error("physical types");

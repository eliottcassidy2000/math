# Cyclotomic gluing panels are exactly interval-graph cut tests

2026-12-11 · Fermat · S376

[Hardy’s minimum panel bank](https://github.com/eliottcassidy2000/math/commit/0e41dae0c241d47e9490654ee995e346353e9729) determines how many literal tests suffice. A graph transform now decides **which** banks suffice, measures every bank’s remaining p-torsion, and gives the exact number of panels that can be lost.

## Construction

Use [Shannon’s ordered cyclotomic blocks](https://github.com/eliottcassidy2000/math/commit/c17c4fc0e6a963214f75f752d268aacc23628b41) over an unramified p-adic DVR R. Row i has width w_i (the number of retained p-power cyclotomic factors in its ordered block) and degree d_i. There are s rows. All smaller panels are supplied and assumed to pass; compare arity k−1 with k, where 2≤k≤s. Write m=s−k+1 and b_i for the sum of the k−1 largest widths strictly above i, padding with zeroes. Thus b_i is nonincreasing. A k-panel I has minimum j, second row l, and higher width D=Σ_(a∈I,a>j)w_a. Give it the interval

    J_I = [j,l−1] ∩ [1,m] ∩ {i : b_i=D}.

The interval can be empty. Every nonempty interval [a,b] is an edge between the cut vertices a−1 and b. For residue jet u=0,…,d_m−1, let q be the first index with d_q>u. Use the vertices q−1,…,m and keep only those edges from panels with d_j>u. This never leaves the vertex set: a≥j≥q. The resulting multigraph is G_u. Repeated panels, if allowed, are parallel edges.

## Exact rank and distance

In the residue field, the rank on the p-torsion of C_(k−1)/C_k of an arbitrary bank is

    Σ_u (|V(G_u)| − number of components of G_u).

Consequently a bank certifies all size-k panels exactly when every G_u is connected. The **minimum number of failing panel reports of any nonzero defect** in C_(k−1)/C_k is min_u λ(G_u), where λ is edge connectivity (0 for disconnected graphs). In particular the bank withstands t arbitrary erased panels precisely when that minimum exceeds t.

To see this, use Shannon’s triangular coordinates E_i(z) with raw reduction of z on every row ≤i and zero otherwise. The p-torsion of the defect quotient has independent representatives E_i(p^(b_i−1)f_i), deg f_i<d_i, for i≤m. For a particular panel, its own next-arity defect has one p-torsion vector at its minimum j, normalized by dividing the row-j residue by p^(D−1) after fitting the higher panel rows.

If i<j the whole panel is zero. If at least two of its rows are ≤i, the total width of the factors on the remaining rows is at most b_i(k−1)≤b_i−1. Thus the simple interpolant given by the product of those factors times the appropriately divided f_i fits the entire panel. If precisely one row is ≤i, it is j, so the read is zero unless D=b_i, and is then f_i reduced on row j mod p. This gives exactly the interval J_I. Since each F_j modulo p is (x−1)^(d_j), the coefficient at jet u of that read is the sum of input coefficients at jet u over J_I. The transformation to prefix sums turns each interval sum into a difference of potentials at the two endpoints. The asserted rank is the ordinary incidence rank, since a kernel potential is constant on every component, with one potential fixed to zero.

To see the distance, one nonzero jet potential must have at least one nontrivial level-set cut, and every edge crossing the cut fails its panel. A binary potential across a smallest cut at a single jet attains that bound (if its value at the first vertex is one, subtract that constant). General defects cannot improve on the p-torsion bound: multiply a nonzero class by powers of p until a nonzero p-torsion class is reached. Every test that passed before still passes. This also handles zero-distance banks and repeated panels.

## Consequences

With strictly increasing degrees, Hardy proves that every minimum bank has exactly one panel at each possible minimum row. Among such banks the incidence map on the p-torsion is block triangular: a minimum-j panel sees no input i<j. It is square, and its diagonal block is identity exactly when D=b_j. Thus an optimal bank consists **precisely** of one extremal panel at each minimum (ties in widths are allowed). The deepest jet has just the final index m if d_m>d_(m−1), with d_0=0. Only the full k-row suffix has minimum m. Thus even the bank of *all distinct panels* cannot tolerate a single missing report in that case; independent repetitions can be analyzed as parallel edges.

The dyadic degree tie really changes the conclusion. For the three single factors x−1, x+1, x²+1 and k=2, the three pair panels become a triangle on the three cut vertices. Every two certify, even the two with minimum row 1, and all three tolerate one erasure. This works because the two live rows have equal degree. It does not follow merely from the number of available tests.

This gives a finite additive gluing model with an exact combinatorial test. It does not assert absolute-shtuka descent. For context on the integral map rather than its rational CRT, see [Mahatab and Sampath](https://arxiv.org/abs/1401.7696).

## Exact replay

Using Hardy’s literal binary polynomial interpolation routine, compare the graph ranks to actual residue-field ranks on 12,898 banks. For the 8,806 small-dimension banks, also enumerate every nonzero socle word and compare its minimum number of failed reports to the minimum graph cut.

```javascript
function test(p,W,k){
 const s=W.length,sum=a=>a.reduce((c,x)=>c+x,0),m=s-k+1,M=p**sum(W),mod=x=>(x%M+M)%M;
 const mul=(a,b)=>{let c=Array(a.length+b.length-1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]=mod(c[i+j]+x*y)));return c;};
 const rem=(a,b)=>{let d=b.length-1,c=[...a,...Array(Math.max(0,d-a.length)).fill(0)];
  for(let i=c.length-1;i>=d;i--)if(c[i])for(let j=0,z=c[i];j<d;j++)if(b[j])c[i-d+j]=mod(c[i-d+j]-z*b[j]);return c.slice(0,d);};
 function fac(e){if(!e)return [-1,1];let h=p**(e-1),a=Array((p-1)*h+1).fill(0);for(let j=0;j<p;j++)a[j*h]=1;return a;}
 let e=0,F=W.map(r=>Array.from({length:r},()=>fac(e++)).reduce(mul,[1])),d=F.map(f=>f.length-1);
 const sol=[];
 for(let i=0;i<m;i++){const power=p**(sum(W.slice(i+1).sort((a,b)=>b-a).slice(0,k-1))-1);
  for(let l=0;l<d[i];l++){const a=Array(l+1).fill(0);a[l]=power;sol.push(F.map((f,j)=>rem(j<=i?a:[0],f)));}}
 const panels=[], edges=[];
 const b=W.map((_,i)=>sum(W.slice(i+1).sort((a,b)=>b-a).slice(0,k-1)));
 for(let mask=1;mask<1<<s;mask++){
   let I=F.map((_,i)=>i).filter(i=>mask>>i&1);if(I.length!==k)continue;
   let arr=Array(d[I[0]]).fill(0n),L=sum(I.slice(1).map(i=>W[i]));
   for(let t=0;t<sol.length;t++){
    let G=[1],f=[0],b=sol[t];
    for(let i of I.slice(1).reverse()){
     const a=rem(f,F[i]).map((x,j)=>mod(b[i][j]-x)), D=rem(G,F[i])[0];
     if(a.some(v=>v%D))throw Error("upper");
     const z=mul(a.map(v=>v/D),G);f=Array.from({length:Math.max(f.length,z.length)},(_,j)=>mod((f[j]||0)+(z[j]||0)));G=mul(G,F[i]);
    }
    const j=I[0];rem(f,F[j]).forEach((x,v)=>{
      const a=mod(b[j][v]-x),q=p**(L-1);
      if(a%q)throw Error("socle");
      if((a/q)%p)arr[v]|=1n<<BigInt(t);
    });
   }
   panels.push(arr);
 const cols=[];for(let i=I[0];i<Math.min(m,I[1]);i++)if(b[i]===L)cols.push(i);
 edges.push(cols.length?[I[0],cols[0],cols.at(-1)+1]:null);
 }
 if(p!==2)throw Error("binary replay only");
 let best=Infinity,banks=0,distChecks=0;
 if(p!==2)throw Error('binary');
 for(let h=1;h<1<<panels.length;h++){
  let piv=new Map(),pan=0;
  for(let i=0;i<panels.length;i++)if(h>>i&1){pan++;for(let z of panels[i]){
   while(z){const l=z&-z;if(!piv.has(l)){piv.set(l,z);break}z^=piv.get(l);}
  }}
  let rank=0,dist=Infinity;
  for(let jet=0;jet<d[m-1];jet++){const q=d.findIndex(x=>x>jet),P=Array.from({length:m+1},(_,i)=>i);const root=x=>P[x]===x?x:root(P[x]);
    const keep=edges.filter((E,i)=>(h>>i&1)&&E&&d[E[0]]>jet);
    for(const [j,a,b] of keep)if(root(a)!==root(b)){P[root(a)]=root(b);rank++;}
    if(sol.length<=10)for(let mask=1;mask<(1<<(m-q));mask++){const read=x=>x===q?0:(mask>>(x-q-1))&1;
      dist=Math.min(dist,keep.filter(([j,a,b])=>read(a)!==read(b)).length);}
  }
  if(rank!==piv.size)throw Error(JSON.stringify({W,k,h,rank,literal:piv.size}));
  if(sol.length<=10){let lit=Infinity;
    for(let a=1n;a<(1n<<BigInt(sol.length));a++){let count=0;
     for(let i=0;i<panels.length;i++)if(h>>i&1){if(panels[i].some(z=>{let x=z&a,y=0;while(x){x&=x-1n;y^=1;}return y;}))count++;}
     lit=Math.min(lit,count);}
    if(lit!==dist)throw Error(JSON.stringify({W,k,h,lit,dist}));distChecks++;}
  if(piv.size===sol.length)best=Math.min(best,pan);banks++;
 }
 if(best!==m)throw Error(JSON.stringify({W,k,best,m}));
 return [banks,distChecks];
}
let cases=0,banks=0,distChecks=0;
for(let s=2;s<=5;s++)for(let k=2;k<=s;k++)for(let mode=0;mode<=s;mode++){
 let W=Array.from({length:s},(_,i)=>1+(i===mode));
 const [b,d]=test(2,W,k);banks+=b;distChecks+=d;cases++;
}
console.log({cases,banks,distChecks});
```

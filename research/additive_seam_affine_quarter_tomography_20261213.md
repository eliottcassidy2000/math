# Affine quarter counts recover every binary seam mask

Let V=F₂^r, q=2^r, r≥2. A named-flat read is the sum of the weights of the unordered pairs contained in that flat. This applies to every real weighted graph on V, hence to binary bad-pair masks regardless of seam cost. Given the full named-half table, exactly (q−1)(q−4)/2 further scalar reads are necessary in the worst case for real weights, and an explicit fixed bank of that many affine quarters suffices. At q=64 this universal bank has 1,890 quarters. This is a linear information bound, not a minimum for binary seam masks. For the specific fifth-cost collision, just **one** adaptive quarter is necessary and sufficient after the named halves.

## Universal bank and inverse

Write f(x,y)=f(y,x), f(x,x)=0; use the unnormalized double Walsh transform G(a,b)=Σ_{x,y}f(x,y)(−1)^{a(x)+b(y)}. The ordered-pair read is twice the unordered one. Multiplying an ordered half read by four yields G(0,0)+G(a,a)+2(−1)^sG(0,a), where a is its normal and s its side. The total edge weight, and hence G(0,0), also follows from the half reads: sum both sides over all nonzero normals; each edge has the same positive multiplicity q/2−1. Thus all diagonal entries and all entries with one index zero are known.

For a dual 2-space W, write Q_W(s) for the quarter with evaluations s∈W*. Character expansion gives one short Walsh transform:
    
    32 read(Q_W(s)) = Σ_{c∈W} (−1)^{s(c)} Σ_{a∈W} G(a,a+c).

The constant coefficient Σ_{a∈W} G(a,a) is known. For each nonzero c∈W, the coefficient is 2G(0,c)+2G(a,a+c), with {a,a+c}=W minus {0,c}. Three of the four quarter reads therefore recover the entire unknown triple for W. Inverse-Walsh then gives the individual entries of f once all triples are known.

To save reads, fix a nonzero normal h and one 2-space W₀ through h. On spaces not containing h read three quarters. For each nonzero c≠h, the zero diagonal of f gives Σ_{a∈V*}G(a,a+c)=0. Only one unknown pair in this equation belongs to a space through h, namely {h,h+c}, so solve it. Now every W through h lacks only one pair (the pair summing to h). Read one quarter from each of these W except W₀, and finish W₀ with the zero-diagonal equation for c=h. With (q−1)(q−2)/6 total spaces and (q−2)/2 through h, the bank size is (q−1)(q−4)/2 exactly. Everything including the last quarter can be fixed in advance.

For optimality after the halves, before imposing zero diagonal there are (q−1)(q−2)/2 unordered unknown pairs: two nonzero, unequal normals each. For each c≠0 there is one independent zero-diagonal equation on the pairs summing to c, and there are no further equations on the unknowns. Each equation has a nonempty support for q≥4, and the supports are disjoint. The c=0 equation concerns only the known transform diagonal. Consequently the half observation has a real kernel of dimension (q−1)(q−4)/2. Fewer further real linear scalar reads cannot kill it; even an adaptive exact algorithm cannot do so on its transcript at the zero matrix (a nonzero real kernel perturbation follows the same queries). Thus the bank attains the unrestricted-real information bound. No binary lower bound of that magnitude is asserted.

## One adaptive quarter repairs the fifth-cost swap

Use the [fifth-cost half-fiber classification](https://github.com/eliottcassidy2000/math/blob/929ad1f870e4d51393282fa93c1b0ec0a13ea9a1/research/shannon_additive_seam_fifth_cost_swap_ambiguity_20261213.md) in its proven rank regime. The two possible masks swap distinct forms b,c on named rows x,y; both forms kill d=x+y and both restrict nontrivially to the original fiber direction K. This covers both the same-fiber and different-fiber collision branches. Choose any a with a(d)=1 and read x+ker(a)∩ker(b). This quarter contains x but not y. On its q/4 difference vectors from x, b=0 and c=1 on exactly q/8 vectors since c is not in span(a,b). Only the edges from x can differ between the two induced masks. Each of those q/8 toggles adds a bad pair except when the difference vector lies in K, where it removes one. Put L=K∩ker(a)∩ker(b). If c is zero on L the two readings differ by q/8; otherwise they differ by q/8−|L|≥q/16, because b restricts nontrivially to K. Thus the two readings never coincide, and a single named flat read distinguishes the assignments. This does not require access to a direct named edge.

## Reproduction

A seeded signed-integer replay reconstructs every entry at q=4,8,16,32,64 using 0,14,90,434,1890 additional quarter reads. The replay supplies the total G(0,0) directly for convenience; the proof above explains how to obtain it from the given halves instead. The reduction from a graph to a symmetric matrix on a marked vector space is exact; neither arbitrary relabelings nor forgetting the marks are part of the observation model.

```js
function test(r) {
  const q=1<<r, H=7, a0=1, sp=2;
  const B=(a,x)=>{let t=a&x,p=0;while(t){p^=1;t&=t-1}return p};
  const W=[];
  for(let a=1;a<q;a++)for(let b=a+1;b<q;b++)if(b<(a^b))W.push([a,b,a^b]);
  let seed=r, rand=()=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed>>>28)-8};
  const F=Array.from({length:q},()=>new Float64Array(q));
  for(let x=0;x<q;x++)for(let y=x+1;y<q;y++)F[x][y]=F[y][x]=rand();
  const count=(a,b,i,j)=>{let n=0;for(let x=0;x<q;x++)if(B(a,x)==i&&B(b,x)==j)for(let y=x+1;y<q;y++)if(B(a,y)==i&&B(b,y)==j)n+=F[x][y];return n};
  const g=Array.from({length:q},()=>new Float64Array(q));
  let base=0, quarters=0;
  g[0][0]=2*count(0,0,0,0);
  for(let a=1;a<q;a++){
    let e=count(a,0,0,0),o=count(a,0,1,0);
    g[a][0]=g[0][a]=2*(e-o);g[a][a]=4*(e+o)-g[0][0];
  }
  const sumdiag=w=>w.reduce((s,a)=>s+g[a][a],g[0][0]);
  const put=(c,a,b,u)=>g[a][b]=g[b][a]=u-g[0][c];
  for(const w of W.filter(w=>!w.includes(a0))){
    const [a,b,c]=w,dt=sumdiag(w), u=[];
    for(let i=0;i<4;i++)u[i]=i<3?(++quarters,32*count(a,b,i>>1,i&1)):4*dt-u[0]-u[1]-u[2];
    put(a,b,c,(u[0]+u[1]-u[2]-u[3])/8);
    put(b,a,c,(u[0]-u[1]+u[2]-u[3])/8);
    put(c,a,b,(u[0]-u[1]-u[2]+u[3])/8);
  }
  function finish(c,a,b){let s=0;for(let j=0;j<q;j++)if(j!=a&&j!=b)s+=g[j][j^c];g[a][b]=g[b][a]=-s/2}
  for(const w of W.filter(w=>w.includes(a0))){
    const b=w.find(t=>t!=a0),c=a0^b;
    finish(b,a0,c);finish(c,a0,b);
    if(!w.includes(sp)){quarters++;
      put(a0,b,c,(32*count(a0,b,0,0)-sumdiag(w))/2-g[0][b]-g[a0][c]-g[0][c]-g[a0][b]);
    }
  }
  finish(a0,sp,sp^a0);
  if(quarters!=(q-1)*(q-4)/2)throw Error("budget");
  for(let x=0;x<q;x++)for(let y=0;y<q;y++){
    let s=0;for(let a=0;a<q;a++)for(let b=0;b<q;b++)s+=(B(a,x)^B(b,y)?-1:1)*g[a][b];
    if(s!==q*q*F[x][y])throw Error("inverse "+[r,x,y]);
  }
  return [q,quarters];
}
console.log([2,3,4,5,6].map(test));
```

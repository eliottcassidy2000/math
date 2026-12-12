# Paired interpolation compresses the physical Pfaffian flag reads

Start with [Hadamard's random flag](https://github.com/eliottcassidy2000/math/commit/91b8508bfcc5e07c834267746d27d14dc8dd008a) and [Euler's physical deletion ladder](https://github.com/eliottcassidy2000/math/commit/6578c17e3bab84c9685c13c825ed0e03eb6d1249). To get the same mixed difference with $2s$ spokes, the binary chart count drops from $4^s$ to $2^s$. In an even palette $\mathbb F_q$, the count drops to $s+1$ when $s<q$; more generally it is at most
$$q^{\lfloor s/(q-1)\rfloor}\big(1+(s\bmod(q-1))\big).$$
These are exact identities of physical half-polynomials, not a replacement for the statistical flag law. In particular the probability of a successful random flag is unchanged.

## Physical proof

Keep all new-new edge colors zero. For the old coordinate space $V$, the half-polynomial of a chart with spokes $v_1,\ldots,v_{2s}$ is a fixed linear image of
$$\prod_i (1+v_i)\quad\text{in }\bigwedge V.$$
Indeed a set of $j$ new vertices that are matched to old vertices contributes its wedge of columns: the old-label incidence sum is the corresponding determinant, with signs immaterial in characteristic two. For a chosen $j$-set of old labels the weight of the residual old matchings is their deletion half-polynomial times $t^{\lfloor n/2\rfloor+s-j-\lfloor(n-j)/2\rfloor}$. Crucially this weight depends on the old labels and $j$, not on which new vertices supply the spokes. This proof works in both parities and does not pretend the alternating pencil's new-new block is zero: the *physical colors* are zero, not its fixed $t$ terms.

For each pair $u,v$, use the two physical spoke columns
$$(u+(1+\lambda)v,\ \lambda v).$$
Their contribution to the exterior product is exactly $1+u+v+\lambda\,u\wedge v$. Thus with one parameter for each pair the mixed exterior term is the leading multilinear coefficient, and for a block of $b$ pairs sharing a parameter it is the coefficient of degree $b$. Extract by evaluating at any $b+1$ palette elements and applying ordinary interpolation. Pack blocks of size $q-1$ plus one remainder. Over $\mathbb F_2$ this is just the two choices $(u,v)$ and $(u+v,0)$ per pair. Six spokes therefore take eight binary charts or four charts over $\mathbb F_4$, instead of 64 independent-column switches. The full-rank lower-level distributions see exactly the same mixed polynomials as before.

All charts in the chosen grid can be carried as nested towers: when moving down to an earlier even prefix, keep that tower's earlier spokes and the zero new-new colors. Only use the subset of interpolation nodes needed by the partial block. If the original core is hidden and $P$ is also wanted, Euler's separate joining-edge toggle still gives it. “Zero” for binary disagreement graphs means leave those new-new orientations as in the fixed reference tournament.

## Lower bounds for parameter interpolation, not arbitrary spectral probes

For an arbitrary multiaffine polynomial in $s$ pair parameters, at least $s+1$ scalar-point evaluations are necessary to recover the top coefficient. Given at most $s$ probe points, assign distinct coordinates to the points, and in each chosen coordinate use the monic linear factor vanishing there; in every remaining coordinate use the coordinate itself. Their product vanishes on the probes and has top coefficient 1. The argument also works on the zero transcript of an adaptive algorithm. With exactly $s+1$ probes, any repeat in any one coordinate lets one factor kill two points, giving the same obstruction. Thus $s+1$ probes require $q\ge s+1$. For binary parameters the unique point representation of the top-coefficient functional uses all $2^s$ evaluations by Möbius inversion. These are bounds for the interpolation abstraction; no lower bound is claimed for arbitrary physical Pfaffian questions.

## Replay

Literal matching-polynomial computation compares all-column switches, pair switches, and common-parameter interpolation. The compact replay below checks 16,932 binary two-spoke instances and 48 six-spoke instances over $\mathbb F_4$ including both old parities. For the $\mathbb F_4$ test, summing the evaluations at all four elements selects exactly degree three.

```js
console.log((()=>{
 const mul=(a,b)=>((b&1)?a:0)^((b&2)?([0,2,3,1][a]):0);
 function pf(B){
  const n=B.length,D=new Int32Array(1<<n),adj=B.map(row=>row.reduce((m,z,j)=>m|(z?1<<j:0),0)); D[0]=1;
  for(let S=1;S<D.length;S++){
   const v0=S&-S,v=31-Math.clz32(v0),T=S^v0;let r=D[T];
   for(let W=T&adj[v];W;W&=W-1){const b=W&-W,u=31-Math.clz32(b),a=D[T^b], f=B[u][v];const hi=(a>>>1)&0x55555555, tt=(((a&0x55555555)^hi)<<1)^hi;r^=(((f&1)?a:0)^((f&2)?tt:0))<<2;}
   D[S]=r;
  }return D.at(-1);
 }
 function ext(B,U){const n=B.length,k=U.length,A=Array.from({length:n+k},(_,i)=>Array.from({length:n+k},(_,j)=>i<n&&j<n?B[i][j]:i<n?U[j-n][i]:j<n?U[i-n][j]:0));return pf(A);}
 const z=(n)=>Array(n).fill(0);
 const mixed=(B,U)=>{let v=0;for(let m=0;m<(1<<U.length);m++)v^=ext(B,U.map((u,i)=>m>>i&1?u:z(B.length)));return v;};
 function chart(U,T){let W=[];for(let i=0;i<U.length;i+=2){const a=U[i],b=U[i+1],t=T[i>>1];W.push(a.map((x,j)=>x^mul(t^1,b[j])),b.map(x=>mul(t,x)));}return W;}
 const pairs=(B,U)=>{let v=0;for(let m=0;m<1<<(U.length>>1);m++)v^=ext(B,chart(U,Array.from({length:U.length>>1},(_,j)=>m>>j&1)));return v;};
 let c=0,d=0,seed=0x81017e3;const rn=n=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n;};
 for(let n=1;n<=4;n++)for(let m=0;m<1<<(n*(n-1)/2);m++){
  const B=Array.from({length:n},()=>z(n));let j=0;for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)B[u][v]=B[v][u]=(m>>j++&1);
  for(let x=0;x<1<<n;x++)for(let y=0;y<1<<n;y++){const U=[x,y].map(k=>Array.from({length:n},(_,i)=>k>>i&1));if(mixed(B,U)!==pairs(B,U))throw Error("binary");c++;}
 }
 for(const n of [4,5,6,7])for(let j=0;j<12;j++){
  const B=Array.from({length:n},()=>z(n));for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)B[u][v]=B[v][u]=rn(4);
  const U=Array.from({length:6},()=>Array.from({length:n},()=>rn(4)));const f=mixed(B,U);
  if(pairs(B,U)!==f||[0,1,2,3].reduce((g,t)=>g^ext(B,chart(U,[t,t,t])),0)!==f)throw Error("F4");d++;
 }return {binary:c,field4:d};
})());
```

# The fourth Gilbreath row has a sharp 4W/3 long-run plateau

For an increasing input confined to an affine strip of vertical width W, the largest possible minimum in a fourth-row run of length L is
```
   3W/2     for L=1 or 2;
   4W/3     for every L>=3.
```
The upper bound for L>=3 has an exact finite dual certificate on seven raw cells. An entirely different periodic ramp attains the lower bound for *all* lengths at once. Actual consecutive-prime blocks attain the long-run constant too. This is a local width theorem, not an absolute or scale-uniform prime-run exclusion.

## The two extremizers

Write a raw increasing tape as an affine drift plus residuals in [0,W]. The second row equals the absolute second differences of the residuals, since the raw increments are positive. All later rows are ordinary absolute differences of the preceding row.

The [third-row peak and triple theorem](https://github.com/eliottcassidy2000/math/blob/6c5f16a4cce3e7d785f50806516ddfbf837b0175/research/weil-gilbreath-three-row-affine-strip-sharp-height-and-triple.md) bounds every third-row cell by 3W/2, which passes to the fourth row. Its period-three carrier [0,W/2,W] has second row proportional to [0,1,1] and its later rows rotate this pattern, giving two successive cells at 3W/2.

For three or more fourth-row cells use the period-four residual ramp [0,W/3,2W/3,W]. Its second row is [0,0,4W/3,4W/3], its third [0,4W/3,0,4W/3], and its fourth the constant 4W/3. Thus the larger third-row peak cannot be used for the long-run extremizer; the period-four slope reset can. Its fifth row is zero. Both periodic carriers can be made increasing by adding a sufficiently steep affine drift.

## Exact certificate on the seven-cell input

Scale W=1 (W=0 is trivial). Represent each residual a_i by a variable in [0,1]. At row two take a sign of each of the five linear forms a_i−2a_(i+1)+a_(i+2), recording the constraint that the signed form is nonnegative. At row three take signs of the four adjacent differences in the chosen second row, and at row four do the same for its three differences. The resulting 2^(5+4+3)=4096 closed sign polyhedra cover all inputs; tie points may appear in more than one and cause no problem.

For each cone augment its integer inequalities A x<=b with a coordinate t>=0 and inequalities saying t is at most each of the three resulting row-four entries. All raw variables are nonnegative. To prove t<=4/3 it suffices to supply a nonnegative integer multiplier vector y and integer denominator q>0 with
```
   y A >= q·e_t      componentwise,       3 y b <= 4q.
```
The replay finds a candidate multiplier using simplex, then checks both displayed inequalities by exact integer arithmetic on **every one of the 4096 cones**. The upper-bound certificate does not trust a rounded simplex objective as evidence: any invalid or missing multiplier stops the replay. The periodic ramp supplies the exact lower bound independently.

## Verified prime saturation

Use the exact best affine strip given by intersecting the named secant-slope intervals in the [third-row theorem](https://github.com/eliottcassidy2000/math/blob/6c5f16a4cce3e7d785f50806516ddfbf837b0175/research/weil-gilbreath-three-row-affine-strip-sharp-height-and-triple.md). The seven consecutive primes
```
  19457, 19463, 19469, 19471, 19477, 19483, 19489
```
have ordinary gap row [6,6,2,6,6,6], fourth row [4,4,4], and best strip width 3, all in unnormalized prime units. A slope of 5 gives the seven residuals [0,1,2,−1,0,1,2] after translating the initial prime to zero; the exact secant certificate shows no smaller width works. The sieve below one million gives 32 positive saturating windows among 78,491 consecutive seven-prime windows. Large finite literal-word coverage at other depths is a separate statistic, as in [the depth-32 capped census](https://github.com/eliottcassidy2000/math/blob/caed154a8d0875f637735bc8ae8869efbac70517/research/littlewood-gilbreath-sharp-cap-for-all-4096-depth32-words.md).

## Archive links and scope

* [Separated Pascal pins](https://github.com/eliottcassidy2000/abstract-structures/blob/239cf08e7f32c4d98f63c8ecaaad11c3e77e5c20/concepts/marked-path-jet-comparison/gilbreath-pascal-separated-pin-rank-and-minimal-obstructions.md) show that exact literal feasibility can depend on hidden global relations even in a binary carrier. Here the sign cone is the requisite mark: dropping it loses the width bound, and keeping it gives a linear dual certificate.
* The [two-residue palette](https://github.com/eliottcassidy2000/abstract-structures/blob/9a2f54abd3c3258b5d820d2d77344b3eb89e60ef/abstract-concepts/two-residue-palette-parity-to-literal-height.md) admits binary exact transport after row three. The real ramp here is not on that binary carrier; no parity argument gives the ratio 4/3.
* [Hadamard's four-row distance plateau](https://github.com/eliottcassidy2000/math/blob/2071e722725247c956fdcd5240e18d2c5b825e8c/research/hadamard-gilbreath-four-row-eight-phase-distance-exception.md) likewise changes the controlling extremizer in row four, but there the competing quantity is a support distance, not an absolute height or strip.

```js
function check(){
function run(depth,L){
 const N=depth+L, v=N+1;
 const zeros=()=>Array(v).fill(0), neg=a=>a.map(t=>-t);
 const start=Array.from({length:N-2},(_,i)=>{let z=zeros();z[i]=1;z[i+1]=-2;z[i+2]=1;return z;});
 let nodes=0,best=-1,pts=[], certificates=[],last=[];
 function lp(A,b){
   const m=b.length, n=v, T=Array.from({length:m+1},()=>new Float64Array(n+m+1)),B=[];
   for(let i=0;i<m;i++){T[i].set(A[i]);T[i][n+i]=1;T[i][n+m]=b[i];B.push(n+i);}
   T[m][n-1]=-1;
   for(let steps=0;;steps++){
    let c=T[m].findIndex((x,i)=>i<n+m&&x< -1e-8);
    if(c<0)break;
    let rr=-1,rat=0;
    for(let i=0;i<m;i++)if(T[i][c]>1e-8){let y=T[i][n+m]/T[i][c];if(rr<0||y<rat-1e-8||Math.abs(y-rat)<1e-8&&B[i]<B[rr]){rat=y;rr=i;}}
    if(rr<0||steps>3000)throw Error("lp");
    let pivot=T[rr][c];for(let j=0;j<=n+m;j++)T[rr][j]/=pivot;
    for(let i=0;i<=m;i++)if(i!==rr){let f=T[i][c];if(f)for(let j=0;j<=n+m;j++)T[i][j]-=f*T[rr][j];}
    B[rr]=c;
   }
   const y=T[m].slice(n,n+m);let u=null,den=1;
   for(;den<=4096;den++){let h=Array.from(y,z=>Math.round(z*den));
    if(h.some(z=>z<0))continue;let good=true;
    for(let j=0;j<n;j++)if(h.reduce((s,a,i)=>s+a*A[i][j],0)<(j===n-1?den:0)){good=false;break;}
    if(good&&Math.abs(h.reduce((s,a,i)=>s+a*b[i],0)/den-T[m][n+m])<1e-8){u=h;break;}
   }
   if(!u)throw Error("not certified");
   const z=u.reduce((s,a,i)=>s+a*b[i],0), x=zeros();
   for(let i=0;i<m;i++)if(B[i]<n)x[B[i]]=T[i][n+m];
   if(z/den>best+1e-8){best=z/den;pts=[{x,num:z,den}];}
   else if(Math.abs(z/den-best)<1e-8&&pts.length<20)pts.push({x,num:z,den});
   if(depth===4&&L===3&&3*z>4*den)throw Error("upper certificate exceeds 4/3");
   certificates.push([z,den]);
 }
 function rec(li,j,A,out,ds){
    if(j===li.length){
     if(ds===depth){let M=A.slice(),b=Array(A.length).fill(0);
      for(let i=0;i<N;i++){let r=zeros();r[i]=1;M.push(r);b.push(1);}
      for(let r of out){let p=neg(r);p[N]=1;M.push(p);b.push(0);}
      nodes++;lp(M,b);
     } else rec(out.slice(1).map((x,i)=>x.map((a,k)=>a-out[i][k])),0,A,[],ds+1);
     return;
    }
    for(let bit of [0,1]){let r=bit?neg(li[j]):li[j];rec(li,j+1,[...A,neg(r)],[...out,r],ds);}
 }
 rec(start,0,[],[],2);
 return {depth,L,nodes,best,pts,distinct:[...new Set(certificates.map(([a,b])=>a/b))].sort((a,b)=>a-b)};
}
return run(4,3);}
const z=check();
if(z.nodes!==4096||Math.abs(z.best-4/3)>1e-12)throw Error("dual replay");
function primes(){
const M=1000000,C=new Uint8Array(M),P=[];
for(let n=2;n<M;n++)if(!C[n]){if(n>2)P.push(n);for(let k=n*n;k<M;k+=n)C[k]=1;}
function fit(a){
 const pairs=[];
 for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)pairs.push([a[j]-a[i],j-i]);
 let w=[0,1];
 for(const [x,b] of pairs)for(const [y,d] of pairs){let u=Math.abs(x*d-y*b),v=b+d;
  if(u*w[1]>w[0]*v)w=[u,v];
 }
 return w;
}
const states=[];
for(let L of [7]){
 let examples=[],count=0;
 for(let i=0;i+L<=P.length;i++){
  let a=P.slice(i,i+L), W=fit(a), row=a;
  for(let d=0;d<4;d++)row=row.slice(1).map((x,j)=>Math.abs(x-row[j]));
  const z=Math.min(...row);
  if(3*z*W[1]>4*W[0])throw Error("bound");
  if(z>0&&(3*z*W[1]===4*W[0])){
   count++;if(examples.length<4)examples.push([a,row,W]);
  }
 }
 states.push([L,count,examples]);
}
return [P.length,states];}
const P=primes();
if(P[0]!==78497||P[1][0][1]!==32)throw Error("prime replay");
console.log(z.nodes,P[1][0]);
```

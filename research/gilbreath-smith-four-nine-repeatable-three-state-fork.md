# A three-state fork prices repeatable reads in the actual Smith-4 and Smith-9 chambers

The [actual chambers](https://github.com/eliottcassidy2000/math/blob/e48d21a5bbe8b1d1d91a453e0a44a066ce26fcfc/research/gilbreath_actual_consecutive_prime_chambers_with_smith_four_and_nine.md) and [Fermat's distinct-name tests](https://github.com/eliottcassidy2000/math/commit/bdb7dd100d8373d608eb006a282ecc7227f69ccd) give four menus: half-gap and prime-label residues, in each chamber. When physically repeating a read is allowed and faults affect individual returned reports, all four have the same exact law with at most e lies and s erasures:
```
adaptive  3e+2+s
fixed     4e+2+2s.
```
For example at one lie and no erasure, repeatable reads cost 5 adaptive or 6 fixed; distinct same-precision names cannot correct that lie. This complements rather than replaces [the extra-precision distinct-name repair](https://github.com/eliottcassidy2000/math/blob/c9e07606fdaacdf504b8418615cbe8b23cc0299d/research/gilbreath_smith_label_observer_one_extra_digit.md).

## Three-state lower certificate

Suppose a state A has opposite verdict from B and C, and the sets S_B and S_C of names differing from A are disjoint and nonempty. A fourth XOR state is not required. Every fixed bank must query each of these sets at least 2e+s+1 times, counting multiplicity: otherwise adversarial replies erase up to s disagreements and split the rest into at most e per truth. This gives the fixed lower bound.

For adaptation, erase the first s reads. Answer according to A until one of the sets first has e+1 named reads (no correct strategy can stop before this point). Continue reporting A on that set and outside the other set. On the other set, provide the A value for its first e reads and the value of the opposing state for its next e. Those e initial reads could have partly occurred before switching strategy, since the other set had at most e reads then. The two opposite verdicts A and its other-set opponent remain jointly possible through the 2e-th read of that set. At least 2e+1 reads there plus e+1 in the first set are necessary. The argument allows non-binary answer alphabets.

## Two-read upper certificate

A clean two-name decoder is enough. Fixed majority needs 2e+s+1 repeats for each name. Adaptively get e+1 non-erased replies of each name, and let b_i be the number of nonplurality replies to name i. The plurality of the name with smaller b_i is certified: any other symbol for that name would cost at least e+1−b_i lies there plus at least b_j on the other name, for a total exceeding e. Extend the other name to 2e+1 non-erased replies for a strict majority. At most e extra reports and s erasures are paid.

## Exact chamber replay

The replay constructs all wheel profiles from the displayed actual chambers and divided rows, then checks both a clean pair and a disjoint fork for each menu. Indices are zero-based. Half-gap labels are read mod p, prime labels mod 4 or 3 respectively. The Smith-9 half-gap menu has a fork even though no four-state XOR rectangle is needed.

```js
const tests=[{"p":2,"L":1157591,"R":1157711,"h":[9,6,3,7,14,1,14,1,5],"c":[0,0,0,3,0,1],"lift":[0,1,2,0,0,3,0,3,0],"start":1,"counts":[16,8],"r":6},{"p":3,"L":28097,"R":28229,"h":[1,5,1,6,14,6,9,1,9,5,4,5],"c":[0,0,0,0,6,2,0,1,6,3],"lift":[0,0,0,0,0,0,6,6,6,0,1,0],"start":2,"counts":[10,6],"r":9}];
const md=(z,p)=>((z%p)+p)%p,dot=(a,b)=>a.reduce((s,z,i)=>s+z*b[i],0);
function kern(B,p,n){
 let A=B.map(row=>row.map(x=>md(x,p))),J=[],h=0;
 for(let j=0;j<n&&h<A.length;j++){
  let i=h;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;
  [A[i],A[h]]=[A[h],A[i]];
  let u=1;while(md(u*A[h][j],p)!==1)u++;
  A[h]=A[h].map(x=>md(x*u,p));
  for(let k=0;k<A.length;k++)if(k!==h&&A[k][j]){
   const w=A[k][j];A[k]=A[k].map((x,i)=>md(x-w*A[h][i],p));
  }
  J.push(j);h++;
 }
 return Array.from({length:n},(_,i)=>i).filter(i=>!J.includes(i)).map(i=>{
  let v=Array(n).fill(0);v[i]=1;J.forEach((j,t)=>v[j]=md(-A[t][i],p));return v;
 });
}
function rows(x){
 let A=x.map((_,i)=>x.map((_,j)=>+(i===j))),Z=[];
 while(x.length>1){
  let V=[],F=[];
  for(let i=0;i+1<x.length;i++){
   const v=x[i+1]-x[i],b=A[i].map((a,j)=>A[i+1][j]-a);
   if(!v&&b.some(Boolean))Z.push(b);
   V.push(Math.abs(v));F.push(b.map(y=>y*Math.sign(v)));
  }
  x=V;A=F;
 }
 return Z;
}
const mod=(x,m)=>(x%m+m)%m;
const F=[
 {g:[[3,5],["000000000","010001010","000100000"]],L:[[1,5],["1111111111","1133331133","3311113311"]]},
 {g:[[7,10],["000000000010","000000000000","121020010212"]],L:[[1,11],["1111111111111","2222222222211","1111111111122"]]}
];
for(let k=0;k<tests.length;k++){
 const {p,h,c}=tests[k], B=rows(h),n=h.length,b=h.map((_,j)=>B.reduce((z,v,i)=>z+v[j]*c[i],0)/(p*p));
 const basis=kern(B,p,n),out=[],Q=p===2?4:p;
 function walk(i,v){if(i===basis.length){for(let a=1;a<Q;a++)if(a%p){let L=[a];for(const x of v)L.push(mod(L.at(-1)+2*x,Q));if(L.every(x=>x%p))out.push({g:v,L,f:!mod(dot(v,b),p)});}return;}
 for(let j=0;j<p;j++)walk(i+1,v.map((x,l)=>mod(x+j*basis[i][l],p)));}
 walk(0,Array(n).fill(0));
 for(const key of ["g","L"]){
  const [[i,j],fork]=F[k][key];
  if(out.some(x=>out.some(y=>x.f!==y.f&&x[key][i]===y[key][i]&&x[key][j]===y[key][j])))throw Error("pair");
  const [a,b,c]=fork.map(s=>out.find(x=>x[key].join("")===s));
  if(!a||!b||!c||a.f===b.f||a.f===c.f||b[key].join()===c[key].join()||a[key].some((z,i)=>z!==b[key][i]&&z!==c[key][i]))throw Error("fork");
 }
}

```

# Exact unrestricted 4,096-row additive seam: 1,046,528

For a covector z[x] at each x of V=F₂^12, mark edge xy bad if dot(z[x]+z[y],x+y)=0. The exact minimum is 1,046,528. Every minimizing mask has eight parallel affine nine-flats, with only within-flat edges bad. The next distinct total is at least 1,046,554 (attainment not established). This is a finite covector-board theorem, not an absolute-shtuka construction.

## Proof

Input: [Euler’s 2,048-row exact solution and convex clique recurrence](https://github.com/eliottcassidy2000/math/blob/4dedd6788c8f6cb16c7c88d690c83f231d8a3097/research/additive_seam_exact_2048_bad_partner_constraint_20261213.md); [direction-code triangle inequality](https://github.com/eliottcassidy2000/math/blob/1165a46dcff0ec62325d4571e62e7ea401d821fa/research/additive_seam_1024_convex_fiber_caps_high_subspace_20261213.md); [Hadamard’s translation-parity inequality](https://github.com/eliottcassidy2000/math/blob/acd75bae687ad0e08f4282513eba7eaae7e96090/research/additive_seam_exact_1024_high_subspace_translation_parity_20261213.md).

Assume no optimal affine half and M≤1046552. Put q=4096 and H=261218. The half-code ceiling gives m_d≤M−4H≤1680. Euler’s recurrence leaves only 0–193 and 1458–1680. Sum over all affine halves to see M≥4H, so at least one high direction exists. For distinct high d,e, direction triangle inequality gives m_(d+e)≥1236>193. Thus high directions plus zero are a subspace U. Write u=|U|, b=u−1. From 4H+1458≤M≤1680b+193(4095−b) and M≥1458b, only u=256 or 512 can occur.

For d∈U nonzero, e outside U, the affine plane at x has two opposite d-edges. Their flags differ iff k, the number of bad edges on the remaining four-edge transverse cycle, is odd. If j counts adjacent bad pairs on the cycle, then k−(k mod 2)≥j, since the maximum j for k=0,1,2,3,4 is respectively 0,0,1,2,4. Summing over (x,d,e), the k counts total 8bX, where X counts all bad edges between U-cosets. Each unordered adjacent bad pair at a vertex with both endpoints in the same foreign coset defines exactly one such rectangle, counted eight times (four starts, two exterior directions). Thus Σj=8S with S=Σ_(x,C foreign) binom(deg_bad(x,C),2). Hadamard’s endpoint-count/Cauchy bound gives total opposite-d disagreement ≥8Σ_d p_u(m_d), where p_u(m)=2m(q−2m)(1−u/q)/4. Hence X≥mean_d p_u(m_d)+S/b. There are N=q(q/u−1) degree slots summing to 2X. Concavity gives X≥P=min p_u over band endpoints. Balancing nonnegative integer slots gives S≥k(D−N(k+1)/2), D=2ceil(P), k=floor(D/N). Concavity also gives M≥min_endpoints[bm+p_u(m)]+S/b. The replay shows positive rational margins at both sizes.

An optimal half is therefore forced at or below the ceiling. The matched-join theorem forces the claimed minimum and rigidity, and excludes a positive defect smaller than 1536 in that branch. Odd totals are impossible: sum the parity over all affine two-planes: every edge belongs to 2^(12−1)−1 planes, an odd number. An explicit upper witness is the pullback of [0,1,3,6,7,4,5,2] on a three-coordinate quotient.

## Reusable translation

Affine two-plane parity → a defect count on the cross-coset graph. Passing only the parity across the plane forgets adjacent bad pairs. Keeping the inequality for their number converts exactly to a convex degree-moment bound. This method transports to other binary rectangle constraints if the same local relation and rectangle incidence multiplicities hold. A203069 is a contrast: named chronology controls what can be certified by a bounded positional frontier, not an algebraic cross-coset invariant. Do not imply the prime recurrence gives this seam proof.

## Full JavaScript replay

The initial recurrence is from Euler’s linked code. It is reproducible standalone.

```js
const C=(n,j)=>{let o=1;for(let i=1;i<=j;i++)o=o*(n-i+1)/i;return o};
const D=(n,r)=>{let a=Math.floor(n/r),b=n%r;return (r-b)*a*(a-1)/2+b*a*(a+1)/2;};
function model(r) {
 const q=2**r, max=r+(r%2), bad=2*r+1+(r%2), base=4;
 const cap=Object.fromEntries(Array.from({length:max-base},(_,i)=>{const j=i+base+1;return [j,Math.floor(Math.min(2**(r-(j-1-(j%2===0?1:0))-1),2**(2*r-(2*j-1)-(j%2===0?1:0)-1)))];}));
 const T=Array.from({length:max+1},()=>[]);for(let n=0;n<=q/2;n++){
  T[base][n]=D(n,base);
  for(let w=base+1;w<=max;w++){
   if(n<w){T[w][n]=T[w-1][n];continue}
   const k=n-w;
   let X=k;for(let a=base+1;a<=w;a++){let budget=C(w,a)*(cap[a]-w+a);let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}
   T[w][n]=Math.min(T[w-1][n],Math.max(D(n,w),X+T[w][k]));
  }
 }
 const K=Array.from({length:bad+1},()=>[]),jb=10;
const jc=a=>{let cap=2**(2*r-(a-1)-(a%4===0?1:0)-2);return Math.floor(cap);};
for(let n=0;n<=q/2;n++){K[jb][n]=D(n,jb);for(let w=jb+1;w<=bad;w++){let v=K[w-1][n];if(n<w){K[w][n]=v;continue;}let k=n-w,X=k;for(let a=jb+1;a<=w;a++){let budget=C(w,a)*(jc(a)-w+a);if(budget<0){X=Infinity;break;}let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}K[w][n]=Math.min(v,Math.max(D(n,w),X+K[w][k]));}}
return {f:m=>m*(q/2+1-m)+2*(T[max][q/2-m]+K[bad][m]),cap};
}


function floor(r,H){
 let q=2**r,f=model(r).f,best=Infinity;
 for(let m=Math.ceil(2*H/(q/2-1));m<=q/2;m++)
   best=Math.min(best,Math.max(4*H+m,f(m),q/2+2+Math.ceil(8*(q/2-1)*H/q)-2*m));
 return best;
}
const values=[[8,976],[9,4000],[10,16188],[11,65122]].map(([r,H])=>floor(r,H));
if(values.join()!=[4000,16188,65121,261218].join())throw Error(values);


const parity=x=>{let o=0;while(x){o^=1;x&=x-1}return o};
let seed=0x51a13;const rnd=()=>{seed=Math.imul(1664525,seed)+1013904223|0;return seed>>>0};
for(let t=0;t<128;t++){
 const q=32,u=2**(1+t%4),b=u-1;
 const z=Array.from({length:q},()=>rnd()>>>27),bad=(x,y)=>1^parity((z[x]^z[y])&(x^y));
 let X=0,S=0,J=0,K=0,delta=0,p=0;
 for(let x=0;x<q;x++)for(let c=0;c<q;c+=u)if(c!==(x&~(u-1))){
  let k=0;for(let y=c;y<c+u;y++)k+=bad(x,y);X+=k;S+=k*(k-1)/2;
 }X/=2;
 for(let d=1;d<u;d++) {
  const n=z.reduce((v,_,x)=>v+bad(x,x^d),0);p+=n*(q-n)*(1-u/q)/4;
  for(let x=0;x<q;x++)for(let e=u;e<q;e++){
   const a=bad(x,x^e), b=bad(x^e,x^d), c=bad(x^d,x^d^e), g=bad(x^d^e,x);
   const k=a+b+c+g,j=a*b+b*c+c*g+g*a, h=bad(x,x^d)^bad(x^e,x^d^e);
   if(h!==(k&1)||k-h<j)throw Error("rectangle");
   K+=k;J+=j;delta+=h;
  }
 }
 if(K!==8*b*X||J!==8*S||delta/8<p||b*X<p+S)throw Error("multiplicity");
}

const q=4096,H=261218,B=1046552,l=1458,h=1680;
const f=model(12).f;
for(let m=0;m<=h;m++)if((f(m)<=B)!==(m<=193||m>=l))throw Error("direction band");
const sizes=[];
for(let u=2;u<=q;u*=2){const b=u-1;if(h*b+193*(q-1-b)>=4*H+l&&l*b<=B)sizes.push(u);}
if(sizes.join()!=="256,512")throw Error("high subspace");
for(const u of sizes){
 const b=u-1,N=q*(q/u-1),p=m=>2*m*(q-2*m)*(q-u)/(4*q);
 const P=Math.min(p(l),p(h)),L=Math.min(b*l+p(l),b*h+p(h)),D=2*Math.ceil(P),k=Math.floor(D/N);
 const S=k*(D-N*(k+1)/2);
 if((L-B)*b+S!==(u===256?528600:200200392))throw Error("exact margin");
}
const tight=[0,1,3,6,7,4,5,2];
for(let i=0;i<8;i++)for(let j=0;j<i;j++)if(!parity((i^j)&(tight[i]^tight[j])))throw Error("quotient");
console.log("4,096 rows verified: exact minimum 1,046,528; nonminimum at least 1,046,554");

```

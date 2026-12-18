# The optimal depth-six inverse fork has a unique root but many trees

On the plus Collatz rail, **1,139,897,834,506,080** eligible depth-six stencils attain the sharp width at root 3575. On the minus rail, **109,883,944,154,907** attain it at root 2077. Children are not ordered: their distinct inverse exponents identify them. The result counts different sets of 127 actual sites, not different display orders. The minima themselves agree with the independent finite-height computation reported in the [signed collar line](https://github.com/eliottcassidy2000/math/blob/495b44992a936402e278e35afcc67bbe93972f1d/research/collatz-depth-four-signed-fork-sharp-finite-collars.md). The new result is the exact winning populations and an offset readout for all 26 near-optimal signed root classes without enumerating their complete trees.

## Isolate the competitive roots and carry

Write the depth-at-most-six values as (s z−σb)/729, with z the root, s=2^h3^(6−d), and b/s≤665/64 (the sum of the six worst one-halving inverse corrections). For z≥256, a slope ratio at least 73728 gives actual ratio at least 73728(1−665/(64·256)), strictly above the limiting 16777216/243. Roots below 256 fail the target directly by the two-child interval recursion in the replay. For the slope ratio below 73728, the [limiting recursion](https://github.com/eliottcassidy2000/math/blob/0da2be212d71d882917058e518c88957c51e78e8/research/weil-collatz-eligible-binary-tree-optimal-limiting-collars-depth-six.md) permits only floor L=486, ceiling U=33554432, and the thirteen listed plus root classes, reflected on the minus rail. The next possible slope ceiling exceeds 73728L. The only low slope vertex is the exponent-one child with b=243.

Inside this slope box, z≥256 also guarantees that the extremal *values* occur at the extreme slopes. The next larger slope above L is 512, and the next smaller slope below U is 31850496. Even charging their worst offsets, 512(z−665/64)>486z and U(z−665/64)>31850496z. The corresponding inequalities for the minus rail are 512z>486(z+1/2) and Uz>31850496(z+665/64). These keep the ordering for either sign.

For each residue class, the optimal width of the slope-box stencils is then (Uz+c)/(486z−σ·243), where c is the smallest achievable maximum of the signed offsets −σb among the top-slope sites. Compute c by the second-smallest feasible child cost, taking the maximum with the current score, and carrying the current affine offset in the state. A cost c+σU/2<0 gives a strictly increasing ratio in z and therefore must choose the first eligible odd root in its class. The other classes do not beat the limit. Exact cross-products give 164525845/2383 and 19121711/277 as the minima, at the two roots above. Both roots are unique by the class comparisons and strict monotonicity.

## Count at the winning offset

With an offset cap fixed, set a valid leaf count to one. At an internal node with child counts n_i, sum n_i n_j over i<j. Counts multiply after the shared root residue and affine state have been fixed, not before. At a top-slope vertex also require −σb≤c. This gives the quoted multiplicities by integer arithmetic. The intermediate counts can exceed exact floating-point precision, so the count recurrence uses BigInt. The count includes distinct site sets: if two paths within a tree shared a site at different depths, the root would return to itself within six accelerated odd steps. The explicit six-step checks exclude this at both winning roots. At a single depth the forward map recovers the word from the site. Because the path from any site to the root is determined, different unordered stencils yield different sets of sites.

This is a sharp instance of the [Moore branching distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/moore-cycle-vs-branching/archive-notes.md): the second-cheapest child gives the optimal cap, but a quadratic count, not that child choice, gives the number of compatible repairs. This local inverse-tree count says nothing about whether a positive cycle contains any of these sites.

## Exact replay

```js
function collar(D,Hmax){
 const P=Array.from({length:D+2},(_,j)=>3**j),R=P[D],M=P[D+1];let out=null;
 const floors=[...new Set(Array.from({length:D+1},(_,d)=>Array.from({length:Hmax-d+1},(_,j)=>2**(d+j)*P[D-d])).flat())].filter(v=>v<=R).sort((a,b)=>a-b);
 let rec=[];for(const L of floors){const memo=new Map();
 function dp(d,h,v){
   const key=(d*(Hmax+1)+h)*M+v;if(memo.has(key))return memo.get(key);
   const s=2**h*P[D-d];let res=Infinity;
   if(s>=L&&v%3){
    if(d===D)res=s;
    else {
      let first=Infinity,second=Infinity,w=2*v%P[D+1-d];
      for(let a=1;h+a<=Hmax;a++){
       if(w%3===1){let q=dp(d+1,h+a,(w-1)/3);if(q<first){second=first;first=q;}else if(q<second)second=q;}
       w=2*w%P[D+1-d];
      }
      res=Math.max(s,second);
    }
   }
   memo.set(key,res);return res;
 }
 for(let v=1;v<M;v++){
  const U=dp(0,0,v);if(!Number.isFinite(U))continue;
  if(U<73728*L)rec.push([L,U,v]);if(!out||U*out.L<out.U*L){out={L,U,roots:[v],r:U/L};}
  else if(U*out.L===out.U*L&&L===out.L)out.roots.push(v);
 }}
 return rec;
}

const classes=collar(6,26);
const roots=[11,110,308,443,659,677,686,767,1172,1253,1388,1739,1901];
if(classes.map(x=>x[2]).join()!==roots.join()||classes.some(x=>x[0]!==486||x[1]!==33554432))throw Error(classes);

const D=6,L=486,U=33554432,R=729,M=2187,P=[1,3,9,27,81,243,729,2187];
function best(v,sig){
 const memo=new Map();
 function f(d,h,r,b){
   const s=2**h*P[D-d];if(!r||r%3===0||s<L||s>U)return [Infinity,null];
   const self=s===U?-sig*b:-Infinity;
   if(d===D)return [self,[]];
   const key=[d,h,r,b].join(",");if(memo.has(key))return memo.get(key);
   let A=[];
   for(let a=1;2**(h+a)*P[D-d-1]<=U;a++){
     const z=2**a*r-sig;if(z%3)continue;
     const [val,t]=f(d+1,h+a,(z/3)%P[D-d],(2**a*b+R)/3);
     if(val!==Infinity)A.push([val,a,t]);
   }
   A.sort((x,y)=>x[0]-y[0]||x[1]-y[1]);const b0=A.length<2?[Infinity,null]:[Math.max(self,A[1][0]),A.slice(0,2).map(x=>[x[1],x[2]])];memo.set(key,b0);return b0;
 }return f(0,0,v,0);
}
function rel(t,sig,z,A=[]){A.push(z);for(const [a,k] of t)rel(k,sig,(2**a*z-sig)/3,A);return A;}
function tiny(z,sig,m,d=0){
 if(z<m||243*z>16777216*m||z%3===0)return false;if(d===D)return true;
 let c=0;for(let a=1;243*(2**a*z-sig)<=3*16777216*m;a++){
   const n=2**a*z-sig;if(n%3===0&&tiny(n/3,sig,m,d+1)&&++c===2)return true;
 }return false;
}
let out=[];for(const sig of [1,-1])for(const v of [11,110,308,443,659,677,686,767,1172,1253,1388,1739,1901]){
 const r=sig===1?v:M-v,z=r%2?r:r+M,[score,t]=best(r,sig),A=rel(t,sig,z);
 out.push([sig,r,z,score,Math.min(...A),Math.max(...A),A.length,new Set(A).size,A.some(x=>x<=0||x%2!==1||x%3===0),JSON.stringify(t)]);
}
let small=[];for(const sig of [1,-1])for(let z=1;z<256;z+=2)for(let m=1;m<=z;m+=2)if(tiny(z,sig,m))small.push([sig,z,m]);

function countMasks(v,sig,cut){const memo=new Map();
 function g(d,h,r,b){const s=2**h*P[D-d];if(r%3===0||s<L||s>U||(s===U&&-sig*b>cut))return 0n;
 if(d===D)return 1n;
 const k=[d,h,r,b].join(",");if(memo.has(k))return memo.get(k);let S=0n,T=0n;
 for(let a=1;2**(h+a)*P[D-d-1]<=U;a++){const z=2**a*r-sig;if(z%3)continue;const n=g(d+1,h+a,(z/3)%P[D-d],(b*2**a+R)/3);T+=S*n;S+=n;}
 memo.set(k,T);return T;}
 return g(0,0,v,0);
}

if(small.length)throw Error(small);
for(const sig of [1,-1]){
 let win=null;
 for(const [s,r,z,c] of out){
   if(s!==sig||2*c+sig*U>=0)continue;
   if(z<256)throw Error("small favorable representative");
   const n=U*z+c,d=L*z-sig*R/3;
   if(!win||BigInt(n)*BigInt(win.d)<BigInt(win.n)*BigInt(d))win={r,z,n,d,c};
 }
 if(win.z!==(sig===1?3575:2077))throw Error(win);
 let v=win.z;
 for(let j=0;j<6;j++){
   v=3*v+sig;while(v%2===0)v/=2;
   if(v===win.z)throw Error("depth collision");
 }
 const count=countMasks(win.r,sig,win.c);
 if(count!==(sig===1?1139897834506080n:109883944154907n))throw Error(count);
}
```

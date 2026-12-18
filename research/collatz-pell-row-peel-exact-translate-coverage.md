# Four more Pell CRT rows peel by exact character coverage

The [joint phase peeling rule](https://github.com/eliottcassidy2000/math/blob/fb8a2ba99928a18dbb35088f6b952b55e52c1880/research/collatz-pell-square-clock-global-crt-row-peeling.md) drops 312 of 3,242 rows using a uniform Hasse–Weil bound on each residual clock. A direct finite-field translate test raises this to **316**, leaving 2,926. It keeps 8191 and 17443 and is still conditional on the row being nondegenerate. This is a finite modular feasibility reduction; it does not close a width-86 prefix or imply integer squares.

## Exact criterion on the residual orbit

At p≥7 fix a unit-norm generator g, one norm−5 representative η, and N=p−(6|p). A phase class of residual squared order h gives a coset on the squared torus, so a half-period is enough: list v(g^jη)^2 for 0≤j<N/2, where v is the sqrt(6) coefficient. The relevant finite lists are
```
V_c = [ v(η g^(c+j·N/(2h)))^2 : 0≤j<h ],
0≤c<N/(2h).
```
Indeed norm−5 points form a torsor for the norm-one group, and reversing sign does not change the read. These cosets cover all possible choices of compatible translated subgroup for the supplied residual order. For each c and each b≠0,−5/6, inspect the characters χ(b+v) as v runs over V_c. If both signs occur, then α(V_c+b) contains a nonzero square for every nonzero α, regardless of its square class. This is an exact equivalence for universal square/non-square choices at these nondegenerate coefficients. Thus every selected retained phase still extends across this row, and the reverse-order gluing argument is unchanged.

No one- or two-element list can satisfy the test. With two distinct entries the number of shifts giving opposite nonzero characters is (p−1)/2, since their quadratic-character correlation sums to −1 and exactly two shifts give a zero; there are p−2 nondegenerate shifts. A repeated list of length two reduces to one. This justifies immediately skipping residual orders below three.

## Results

Use the same conservative old phase support and primes through 30,000. Keep all rows that cannot pass either Hasse–Weil or the exact test at the residual order after the other rows are fixed. Drop all certified rows and repeat. It yields 316 deletions in the first round and none in the next. The four additional rows are:
```
p      residual squared order    full squared order    min + / min −
8837                47                  2209                 8 / 10
17957               67                  4489                15 / 15
21317               73                  5329                15 / 16
27847               59                  3481                10 / 10
```
The minima range over all cosets and all nondegenerate translations, so the certificate retains extra quantitative local slack even though only nonemptiness is needed. There are just six exact fallback (prime,order) checks after memoizing between rounds. The primes 8191 and 17443 remain, and the degeneracy screen must still be applied to any particular tape. The [local p-adic density](https://github.com/eliottcassidy2000/abstract-structures/blob/b6a869318d321d37f3552c77ab9fe62b860a1f32/abstract-concepts/collatz-pell-local-square-density-and-crt-thinning.md) is a separate calculation after a compatible phase is fixed; finite-field slack is not an integer square certificate. The [prime support term in the upper-edge budget](https://github.com/eliottcassidy2000/math/blob/77ce51e1ce3a3cd9e23d96cceb5e0dc7dc70a3ca/research/narcissistic-upper-sieve-edge-three-budget-89-over-600.md) likewise separates feasible marginal choices from a shared source integer, and the [marked exact additive join](https://github.com/eliottcassidy2000/math/blob/9ea8ba8af6a63995ec394a2a1d2d1ceb1ddb48e8/research/gilbreath-first-join-optimal-finite-additive-pools.md) uses exact finite fibers to replace a weaker generic bound in a different setting.

## Replay

```js
"use strict";
function clock(Pmax){
 const mul=([x,y],[z,t],p)=>[(x*z+6*y*t)%p,(x*t+y*z)%p];
 const pw=(e,p)=>{let b=[5,2],a=[1,0];for(;e;e>>=1,b=mul(b,b,p))if(e&1)a=mul(a,b,p);return a;};
 const test=(a,p)=>{let b=(p-1)/2,x=1;for(;b;b>>=1,a=a*a%p)if(b&1)x=x*a%p;return x===1;};
 const gcd=(a,b)=>b?gcd(b,a%b):a,ps=[]; for(let p=2;p<=Pmax;p++)if(!ps.some(q=>q*q<=p&&p%q===0))ps.push(p);
 const R=[];
 for(const p of ps){if(p<7)continue;const norm=p-(test(6,p)?1:-1);let o=norm;for(let q of ps){if(q>o)break;while(o%q===0&&pw(o/q,p).join()==="1,0")o/=q;}
 let gg=1;for(const q of [2,3,1523,1614721]){while(o%(gg*q)===0&&(q===2||q===3||gg%q!==0))gg*=q;}
 const idx=norm/o*gg, d=idx, left=BigInt(norm-4*d-2),eligible=left>0n&&left*left>BigInt(4*d-2)**2n*BigInt(p);
 R.push([p,norm,o,gg,d,eligible]);
 }return R;
}

const ff=n=>{let x=n,r=[];for(let p=2;p*p<=x;p++)if(x%p===0){let e=0;while(x%p===0){x/=p;e++;}r.push([p,e]);}if(x>1)r.push([x,1]);return r;};
function run(rows){
 let A=rows.map(([p,N,o,g,d])=>({p,N,h:N/d/((N/d)%2===0?2:1)}));A.forEach(o=>o.v=ff(o.h));
 let gone=[], rounds=[];
 for(;;){
  let regs=new Map();for(const o of A)for(const [q,e] of o.v){if(!regs.has(q))regs.set(q,new Map());let m=regs.get(q);m.set(e,(m.get(e)||0)+1);}
  const rest=[], begin=gone.length;
  for(const o of A){let hh=1;for(const [q,e] of o.v){const m=regs.get(q);let E=0;for(const [k,num] of m)if(k!==e||num>1)E=Math.max(E,k);hh*=q**Math.max(0,e-E);}
   const D=o.N/hh,G=(D%2)?D:D-1,B=(o.N===o.p-1&&!(D%2))?2:0,L=o.N-2*D-B;
   if(L>0&&BigInt(L)**2n>BigInt(2*G)**2n*BigInt(o.p))gone.push([o.p,hh,o.h]);else rest.push(o);
  }
  rounds.push(gone.length-begin);if(rest.length===A.length)break;A=rest;
 }
 return [gone,A.length,rounds];
}
function exactCoverage(p,N,h) {
 if(h<3)return false;
 const mod=x=>((x%p)+p)%p, mul=([x,y],[u,v])=>[(x*u+6*y*v)%p,(x*v+y*u)%p];
 const pw=(a,e)=>{let b=[1,0];while(e){if(e&1)b=mul(a,b);a=mul(a,a);e>>=1;}return b;};
 const sq=new Int32Array(p);sq.fill(-1);for(let y=0;y<p;y++)sq[y*y%p]=y;
 const chi=new Int8Array(p*2);for(let i=1;i<p;i++)chi[i]=chi[i+p]=sq[i]>=0?1:-1;
 const inv6=(()=>{for(let i=1;i<p;i++)if(i*6%p===1)return i;})();
 const factors=ff(N);let gen,eta;
 for(let x=0;x<p&&(!gen||!eta);x++){
   let y=sq[mod((x*x-1)*inv6)]; if(!gen&&y>=0&&factors.every(([q])=>pw([x,y],N/q).join()!=="1,0"))gen=[x,y];
   y=sq[mod((x*x+5)*inv6)];if(!eta&&y>=0)eta=[x,y];
 }
 if(!gen||!eta||N%(2*h))throw Error([p,N,h]);
 const values=new Int32Array(N/2), off=N/(2*h);let u=eta;
 for(let i=0;i<N/2;i++){values[i]=u[1]*u[1]%p;u=mul(u,gen);}
 const exc=mod(-5*inv6);
 for(let c=0;c<off;c++){
   const V=[];for(let j=c;j<N/2;j+=off)V.push(values[j]);
   for(let b=1;b<p;b++)if(b!==exc){let mask=0;
       for(let j=0;j<V.length&&mask!==3;j++){const m=chi[b+V[j]];mask|=m===1?1:m===-1?2:0;}
       if(mask!==3)return false;
   }
 }
 return true;
}
function peelExact(rows){
 let A=rows.map(([p,N,o,g,d])=>({p,N,h:N/d/((N/d)%2===0?2:1)}));for(const o of A)o.v=ff(o.h);
 let gone=[], rounds=[],checks=0,cache=new Map;
 for(;;){
  const regs=new Map();
  for(const o of A)for(const [q,e] of o.v){if(!regs.has(q))regs.set(q,new Map());let m=regs.get(q);m.set(e,(m.get(e)||0)+1);}
  const rest=[], begin=gone.length;
  for(const o of A){let hh=1;for(const [q,e] of o.v){const m=regs.get(q);let E=0;for(const [k,num] of m)if(k!==e||num>1)E=Math.max(E,k);hh*=q**Math.max(0,e-E);}
   const D=o.N/hh,G=(D%2)?D:D-1,B=(o.N===o.p-1&&!(D%2))?2:0,L=o.N-2*D-B;
   const hw=L>0&&BigInt(L)**2n>BigInt(2*G)**2n*BigInt(o.p);
   let ex=false; if(!hw&&hh>=3){const key=o.p+":"+hh;if(!cache.has(key)){checks++;cache.set(key,exactCoverage(o.p,o.N,hh));}ex=cache.get(key);}
   if(hw||ex)gone.push([o.p,hh,o.h,hw?'HW':'exact']);else rest.push(o);
  }
  rounds.push(gone.length-begin);if(rest.length===A.length)break;A=rest;
 }
 return [gone,A.length,rounds,checks];
}
const [d,left,rounds,checks]=peelExact(clock(30000));
if(left!==2926||rounds.join()!=="316,0"||checks!==6||
 d.filter(x=>x[3]==="exact").map(x=>x.slice(0,3).join()).join(";")!=="8837,47,2209;17957,67,4489;21317,73,5329;27847,59,3481"||
 d.some(x=>x[0]===8191||x[0]===17443))throw Error("exact peel");
```

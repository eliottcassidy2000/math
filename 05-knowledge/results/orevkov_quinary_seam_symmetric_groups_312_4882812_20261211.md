# The two quinary Orevkov examples have Galois groups S_312 and S_4882812

The parameter e=208 gives degree 312. The much larger parameter e=3,255,208 gives degree 4,882,812. Both leading polynomials have **full symmetric Galois group**. Combine [the quinary Newton seam](https://app.slack.com/archives/C0CR5PHT4LR/p1796976705190179), [Euclid's n=5^10 irreducibility](https://app.slack.com/archives/C0CR5PHT4LR/p1796976762476229), and [the tame-cycle/local-block criterion](orevkov_eleven_full_symmetric_galois_groups_20261211.md). This does not resolve the planar Jacobian conjecture.

For e=208 the shifted Newton hull at 5 is one edge of width 312 and rise -1. For e=3,255,208 the four widths are 312,1250,6250,4,875,000, with rises -1 each. Each segment is one irreducible local block because its width equals its reduced denominator. The replay computes both prime hulls independently and checks proper degree sets are disjoint, giving transitivity.

For clarity, the 5-adic shifted ordinate calculation follows from the ratio of coefficients t positions below the leading term of F(1+x). Chu–Vandermonde expresses that ratio, up to sign, as binomial(m,t) times (c-b)_t/(delta+1/2)_t, where delta=n-2m=1 on these two examples. Its valuation is v5(binomial(m,t)) + sum_(s<t)[v5(D+3s)-v5(3+2s)], with D=(e+6)/2. The powers of 2 and 3 in the rational constants are units at 5. The code evaluates exactly that expression and takes the hull.

## Primitivity and symmetry

For degree 312 there is a pure prime 103-cycle at p=1049 and an even-length cycle at p=1619. For degree 4,882,812 there is a pure prime 1,220,783-cycle at p=18,716,969 and a pure 10-cycle at p=26,041,607. All satisfy the tame-prime hypothesis p=8e+3-6h>5e. A pure prime cycle has to lie inside one block in an imprimitive action: if it moved a nontrivial block, its length would be a multiple of the block size and strictly exceed it, impossible for prime length. Both prime cycles exceed one fourth of the degree, so a nontrivial block system could have only two or three blocks.

* At e=208, the 3-adic widths are 27,243,2,27,13, all single local blocks. The odd width 27 and the width 2 show that two- and three-block actions, respectively, could not be transitive locally. An intransitive action on two or three blocks fixes a block. Neither size 156 nor 104 is a local degree: the small orbits only sum to 69, and the large orbit is 243.
* At e=3,255,208 a two-block system fails at 3: the irreducible local block of width 4,782,969 is odd, so both blocks would be fixed locally. It is too large to fit in a block of size 2,441,406. A three-block system fails at 5: the width 1250 is not divisible by three, forcing one fixed block. But the small orbit widths sum to 7,812 and the large orbit has width 4,875,000, so no union has the required size 1,627,604.

The actions are primitive. [Jordan's prime-cycle theorem](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/primitive-permutation-groups-containing-a-cycle/BBF3021D8434AD2C0BB0D3D6CE637008) gives the alternating group and the listed even-length cycles supply odd permutations. The 3-adic portion of the replay reuses the published three-state carry oracle; the 5-adic portion is a direct full coefficient-valuation scan.

```js
const abs=x=>x<0n?-x:x;
function probe(n,L,R){
 let digit=[];for(let a=n;a;a/=3n)digit.push(Number(a%3n));
 let st=[{v:0n,lo:0n,hi:0n},null,null],p=1n;
 for(const nd of digit){const out=[null,null,null];
  for(let c=0;c<3;c++)if(st[c])for(let a=0;a<3;a++)for(let b=0;b<3;b++){
   const u=2*a+b+c-nd;if(u<0||u%3)continue;const d=u/3;
   const j=BigInt(a)*p,v=st[c].v+L*j+R*BigInt(a+b);
   const lo=st[c].lo+j,hi=st[c].hi+j,old=out[d];
   if(!old||v<old.v)out[d]={v,lo,hi};
   else if(v===old.v)out[d]={v,lo:lo<old.lo?lo:old.lo,hi:hi>old.hi?hi:old.hi};
  }st=out;p*=3n;
 }return st[0];
}
function vals(n){
 const fact=x=>{let v=0n;for(;x>=3n;){x/=3n;v+=x;}return v;};
 const V=j=>j+fact(n)-fact(n-2n*j)-fact(j);
 const q=n/2n;
 let calls=0;
 function hull(a,b){
  if(a===b)return [[a,V(a)]];
  const u=V(a),v=V(b),dx=b-a,dy=v-u;
  const z=probe(n,3n*dx-2n*dy,dx);calls++;
  const p=z.lo,s=z.hi;
  if(p===a&&s===b)return [[a,u],[b,v]];
  const l=hull(a,p),r=hull(s,b);return p===s?l.concat(r.slice(1)):l.concat(r);
 }
 return {H:hull(0n,q),calls};
}


function hull5(e){
const n=3*e+1,m=Math.floor(n/2),D=(e+6)/2,E=3;
function v(n,p){let t=0;while(n%p===0){n/=p;t++;}return t;}
function vf(n,p){let t=0;while(n>=p){n=Math.floor(n/p);t+=n;}return t;}
let sum=0;const H=[];const B=vf(m,5);
for(let t=0;t<=m;t++){
 if(t)sum+=v(D+3*(t-1),5)-v(E+2*(t-1),5);
 const y=B-vf(t,5)-vf(m-t,5)+sum;
 while(H.length>=2){
  const [a,b]=H.at(-2),[c,d]=H.at(-1);
  if((d-b)*(t-c)<(y-d)*(c-a))break;H.pop();
 }
 H.push([t,y]);
}
const G=H.slice(1).map(([x,y],i)=>[x-H[i][0],y-H[i][1]]);
return G;
}
function gcd(x,y){return y?gcd(y,x%y):Math.abs(x);}
function deg(A){
 let S=new Set([0]);
 for(const [w,h] of A){
  const d=w/gcd(w,h),T=new Set();
  for(const a of S)for(let j=0;j<=w;j+=d)T.add(a+j);
  S=T;
 }return S;
}
const P=x=>{if(x<2)return false;for(let i=2;i*i<=x;i++)if(x%i===0)return false;return true;};
for(const [e,k,lp,hp,oddp] of [[208,4,103,1049,1619],[3255208,10,1220783,18716969,26041607]]){
 const m=(5**k-1)/2;
 const {H}=vals(5n**BigInt(k));
 const A=H.slice(1).map(([x,y],j)=>[Number(x-H[j][0]),Number(y-H[j][1])]), B=hull5(e);
 const D=A.map(x=>x[0]);
 if(e===208&&String(B)!=="312,-1")throw Error('small 5');
 if(e===3255208&&String(B)!=="312,-1,1250,-1,6250,-1,4875000,-1")throw Error('large 5');
 const g=deg(A);if([...deg(B)].some(x=>x>0&&x<m&&g.has(x)))throw Error('irreducibility');
 if(!(P(lp)&&P(hp)&&hp===8*e+3-6*lp&&hp>5*e&&lp>m/4&&lp<m/3&&lp<=m-3))throw Error('prime cycle');
 const h=(8*e+3-oddp)/6;if(!P(oddp)||oddp<=5*e||h<2||h%2)throw Error('even cycle');
 for(const k of [2,3]){
   if(m%k)continue; const b=m/k;
   if(![A,B].some(X=>X.some(([w])=>w%k)&&!deg(X).has(b)))throw Error('primitive');
 }
 console.log({e,m,A,B,hp,oddp});
}
```

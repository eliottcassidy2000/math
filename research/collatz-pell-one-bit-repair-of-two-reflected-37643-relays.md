# One bit repairs the folded 37643 Pell digit

The [least unfolded single-prime read](https://github.com/eliottcassidy2000/math/blob/0786528eb3cab014024d6fa0771a0c2a424a6968/research/collatz-pell-unfolded-relays-37643-and-3162011.md) uses 3162011. The [two folded-prime reads](https://github.com/eliottcassidy2000/math/blob/a5e94f4642dcb04c3d2109b3bbff05b830e4d082/research/ramanujan-collatz-pell-two-reflections-and-37643-relay.md) instead use 225859 and 752861. **After reading 225859, exactly one bit of 752861 suffices for the digit; if the branch is also unknown and requested, exactly two bits suffice.** The digit bit does not require knowing the branch or the additional coarse coset of 752861. These are bits of an unshifted raw address, not additional marked readings of a shifted orbit.

## The reflection path

Put q=37643, let e be the exponent modulo q, and denote the reflection maps by s₀(e)=30179−e and s₁(e)=16529−e. The first address determines e up to s₀. At the second prime any equal raw addresses have the same e, or e's related by s₁, even if their other coarse phases differ. To derive the constants, use U=5+2√6 and c=(7−2√6)/5, the conjugate/seed ratio. If the order at p is dq, solve (U^d)^r=c^d in the projected subgroup. Here d is even, so a common minus sign does not affect r. The two resulting r's are 30179 and 16529.

Define f=16529/2 and normalize
```
t = (e−f)/(30179−16529) mod q, in {0,…,q−1}.
bit = min(t,q−t) mod 2.
```
Then s₁ sends t to −t and preserves the bit. Thus the bit is a function of the **raw address at 752861**, without selecting a root, branch, or coarse coset first. The other reflection sends t to 1−t and reverses the bit except at its own fixed point. One way to see this is to quotient by the first reflection t↦−t: the quotient distance runs from 0 to (q−1)/2, and every nontrivial edge from t↦1−t joins consecutive distances. This is a path, and the bit is its alternating coloring. Decode by retaining the one candidate from the first address with the reported bit. There are 18821 zero phases and 18822 one phases. Zero bits of help are impossible because the first address has nontrivial two-digit fibers.

The argument works for any odd prime q and different reflection centers. For an odd composite modulus n, write g=gcd(n,C₀−C₁) and assume the centers differ. Modulo g exactly one translation orbit is fixed by reflection and contributes a path. Each pair of exchanged translation orbits contributes a cycle of length n/g after contracting the s₁ pairs. These cycles are odd, so the minimum alphabet is three, not two, when g>1. The path-only case occurs exactly when the center difference is a unit.

## Branch bit and sharp auxiliary prime

At 752861 the square-read sign shift is 10q, even, and the full reflection exponent is 581174 modulo 20q, also even. Thus all equal raw addresses agree on exponent parity. Appending that parity to the digit bit gives two bits from one raw address, recovering both quantities. At 225859 the sign shift is q, odd, so each of the two digit choices of any nontrivial fiber occurs on both branches. The actual seed guards and earlier coarse boards leave the new q digit free on either branch by CRT. In particular on the common zero chain, where both branches remain possible before the repair, four targets share a first address. Recovering both needs at least two bits on that fiber.

For unshifted raw reads, 752861 is the least possible auxiliary prime even for just the digit. Among smaller primes, only 225859 itself has an address period divisible by q; this follows by checking p≡±1 mod q and testing U's order. For any bank of smaller raw reads, hold the exponent fixed modulo all q-free factors of their periods and of the fixed older coarse guards. Use CRT to choose the other digit in a nontrivial reflection pair at 225859, in the same branch if desired. All smaller raw reads still agree. This bound does not apply to a shifted measurement at the same prime, or to directly reading the target fine digit at 37643.

## Three symbols are sharp for the 199/601 blind boards

On the [25-phase two-branch board](https://github.com/eliottcassidy2000/math/blob/a0da43f3f9654f248487dd25378d7e1cf18b4080/research/collatz-pell-two-blind-raw-boards-199-601-recover-branch.md), the first board pairs even j with odd 3−j and the second pairs even j with odd 15−j. Label each second-board address by its even representative j. At a fixed first-board address the two possible second-board representatives are j and j+12 mod 25. This gives a single 25-cycle. Thus a bit of the 601 address cannot supplement a raw 199 address to recover the branch and the digit, despite the first board leaving just two candidates. Three symbols suffice: in the cyclic order j=12t mod 25, alternate labels 0 and 1 through t=23 and label t=24 by 2. Both reflections exchange the branches, so there is no fixed endpoint to turn this cycle into a path.

## Replay (JavaScript)

```js
const OUT=console.log;
const mod=(x,p)=>(x%p+p)%p,M=(a,b,p)=>[mod(a[0]*b[0]+6n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)];
const isp=p=>{if(p<2n)return false;for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;return true;};
function pw(n,p,u=[5n,2n]){let a=[1n,0n];for(;n;n>>=1n,u=M(u,u,p))if(n&1n)a=M(a,u,p);return a;}
function fp(x,n,p){let a=1n;for(;n;n>>=1n,x=x*x%p)if(n&1n)a=a*x%p;return a;}
function order(p){let m=p-fp(6n,(p-1n)/2n,p);if(m===1n)m=p+1n;else m=p-(fp(6n,(p-1n)/2n,p)===1n?1n:-1n);
 let n=m;for(let d=2n;d*d<=n;d++){if(n%d===0n){while(n%d===0n)n/=d;while(m%d===0n&&pw(m/d,p).join()==="1,0")m/=d;}}
 if(n>1n)while(m%n===0n&&pw(m/n,p).join()==="1,0")m/=n;return m;}

function inv(x,p){return fp(x,p-2n,p)}
function nxt(q){
 let excluded=[];
 for(let k=1n;k<=20000n;k++)for(const s of [-1n,1n]){
  const p=2n*k*q+s;if(!isp(p))continue;const t=order(p);
  if(t%q){if(excluded.length<40)excluded.push([p+"",t+""]);continue;}
  const step=t/q,c=[7n*inv(5n,p)%p,mod(-2n*inv(5n,p),p)],crit=[];
  for(let a=0n;a<step;a++){let z=M(c,pw((2n*t-2n*a)%t,p),p);if(pw(2n*q,p,z).join()==="1,0")crit.push(a+"");}
  return {q:q+"",p:p+"",t:t+"",step:step+"",crit,ret:pw(t,p*p).map(String),excluded};}
}


const assert=c=>{if(!c)throw Error("certificate");};
const q=37643n, p0=225859n,p1=752861n;
const centers=[];
for(const p of [p0,p1]){
 assert(isp(p));const t=order(p),d=t/q;
 assert(t===q*(p===p0?2n:20n));
 const c=[7n*inv(5n,p)%p,mod(-2n*inv(5n,p),p)],v=pw(d,p),goal=pw(d,p,c);
 let w=[1n,0n],hits=[];
 for(let j=0n;j<q;j++){if(w.join()===goal.join())hits.push(j);w=M(w,v,p);}
 assert(hits.length===1);centers.push(hits[0]);
}
assert(centers.join()==="30179,16529");
const [C0,C1]=centers,f=C1*inv(2n,q)%q,scale=inv(C0-C1,q);
const bit=e=>{const t=mod((e-f)*scale,q);return (t<q-t?t:q-t)%2n;};
let n=0n,m=0n;
for(let x=0n;x<q;x++){
 const r0=mod(C0-x,q),r1=mod(C1-x,q);
 assert(bit(x)===bit(r1)); if(r0!==x){assert(bit(x)!==bit(r0));m++;}
 n+=bit(x);
}
assert(m===37642n&&n===18822n);
const present=[];
for(let k=1n;2n*k*q-1n<p1;k++)for(const s of [-1n,1n]){
 const p=2n*k*q+s;if(p<p1&&isp(p)){const t=order(p);if(t%q===0n)present.push(p);}
}
assert(present.join()==="225859");
const p=p1,d=20n,t=20n*q;
const cc=[7n*inv(5n,p)%p,mod(-2n*inv(5n,p),p)];
assert(pw(581174n,p).join()===cc.join());
assert(581174n%2n===0n&&(t/2n)%2n===0n);
let z=[6n,1n];const literal=new Map();
for(let e=0n;e<t/2n;e++){
 const x=z[0]*z[0]%p,b=2n*(e%2n)+bit(e),old=literal.get(x);
 if(old!==undefined)assert(old===b);else literal.set(x,b);
 z=M(z,[5n,2n],p);
}
assert(literal.size===188216);
OUT({centers:centers.map(String),nonfixed:String(m),ones:String(n)});
```

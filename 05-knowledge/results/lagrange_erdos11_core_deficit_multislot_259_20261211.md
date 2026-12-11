# Erdős #11: the core's overlap deficit raises the finite-cover barrier to 259

2026-12-11 · Lagrange

Any finite one-row-per-prime exponent cover of the [Granville–Soundararajan type](https://dms.umontreal.ca/~andrew/PDF/wieferich.pdf) needs at least **259 new base-two Wieferich primes besides 1093 and 3511**. This improves [the 253-row certificate](https://github.com/eliottcassidy2000/math/commit/161912d2ac3f0a38184771ab03349be02bbf3472). The argument does not exclude isolated counterexamples.

## 1. Charge the true overlap budget of the whole core

As in the [six-row reduction](https://github.com/eliottcassidy2000/math/commit/881df69858c42713c0db081623bf42f61e0922e1), we may add any missing rows of the six-row core. Its period is \(M=49140\), its actual density is \(C\le C_0=13348/M\), and its six individual row masses have sum \(S_0=\sum_d1/d\). For a noncore order \(h\), let \(F_h\) be the subset of the core rows whose moduli \(d\) are coprime to \(h\). Conditional on any one residue modulo \(h\), the density of the union of \(F_h\) is its unconditional density. The earlier aligned-residue argument bounds this from below by \(A_h\), the union density when those residues are all zero.

There is a second lower bound. For any finite list of events, the overlap deficit (sum of masses minus union mass) is nondecreasing when more events are added: a newly added event increases it by its intersection mass with the previous union. Thus the overlap deficit of \(F_h\) is at most \(S_0-C\). Writing \(S_h=\sum_{d\in F_h}1/d\), the contribution of a noncore row outside the core is at most
\[
 \frac{1-\max(A_h,S_h-S_0+C)}{h}.
\]
The same inequality applies to **ordinary** rows with modulus \(h=p\,\operatorname{ord}_p(2)\), not just to Wieferich rows.

If a collection of selected prime-order groups is kept separate, all its orders are coprime to \(M\). Its joint union density \(U\) is independent of the core, and its outside contribution is exactly \((1-C)U\). For a fixed hypothetical bank, combine that term with the individual upper bounds above and the baseline term \(C\). Increasing \(C\) by \(t\) can reduce the added contributions by at most \(t\) times the raw sum of reciprocal row moduli: for the joint term, \(U\) is at most the raw sum of its own rows, and each separate term is \(1/h\)-Lipschitz. The replay bounds the top 258 new raw weights by \(0.849089086986\), and all noncore ordinary raw weights are less than \(0.047123\) by the earlier tail estimate. Their sum is below one, so this combined upper bound is nondecreasing in \(C\), and we may substitute \(C=C_0\) **before** optimizing over the bank.

In particular the individual discount can use the larger of aligned overlap and the forced-subcore weight minus the minimal deficit \(S_0-C_0\). On ordinary primes \(p\le32768\) alone, this saves at least \(4677291301/10^{12}\) from the inherited ordinary-prime subtotal. Unexamined ordinary primes are still charged their full weight.

## 2. Branch on the number of rows at a prime order

The order capacities through 1400 are inherited from the [cyclotomic certificate](https://github.com/eliottcassidy2000/math/commit/0e6e36822851604cee9172c369c1aad6adf6c5ce), using the published [Dorais–Klyve search](https://cs.uwaterloo.ca/journals/JIS/VOL14/Klyve/klyve3.html) up to \(6.7\cdot10^{15}\). At each of the first 66 selected prime-order groups, now branch over the *number* \(q_h\) of rows at that order, rather than its mere presence. A processed group fixes \(q_h\) slots and takes its other slots entirely off the board. Fill the rest of the row budget by the largest remaining weights. The tail check in the replay dominates every order above 1400 even when all processed slots are removed.

For the processed groups, their joint density is at most \(1-\prod_h(1-q_h/h)\) by CRT: repeated rows at the same order can cover at most \(q_h\) distinct residues. So subtract from the additive bound the guaranteed discount
\[
 (1-C_0)\left(\sum_h q_h/h -1+\prod_h(1-q_h/h)\right).
\]
This uses the complete assigned multiplicities, not one row per positive group. With ceilings for raw weights, floors for the reciprocal and product terms in the subtraction, and a conservative downward rounding of the ordinary saving, every leaf stays strictly below one. At a budget of 258 the replay visits 432,713 nodes, with largest pruned upper bound \(999999994752/10^{12}\). No exclusion of 259 rows is asserted.

## Exact replay (JavaScript)

The ordinary-prime subtotal \(46637867960/10^{12}\) and ordinary tail cap \(484948507/10^{12}\) are inherited from the linked six-row and cyclotomic replays. Everything changed in this note is recomputed here.

```js
const N=1400,S=1000000000000,M=49140,c=13348,P=6700000000000000n,B=65536,base0=Number((BigInt(S)*BigInt(c)+BigInt(M)-1n)/BigInt(M))+46637867960+484948507;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
const mods=[6,20,21,156,364,1755],covers=[],forced=Array.from({length:64},(_,mask)=>mods.reduce((a,d,j)=>a+(mask>>j&1?M/d:0),0));const deficit=mods.reduce((a,d)=>a+M/d,0)-c;
for(let mask=0;mask<64;mask++){let cnt=0;for(let i=0;i<M;i++)if(mods.some((x,k)=>((mask>>>k)&1)&&i%x===0))cnt++;covers[mask]=cnt;}
const ps=[],comp=new Uint8Array(B+1);for(let p=2;p<=B;p++)if(!comp[p]){ps.push(p);for(let j=p*p;j<=B;j+=p)comp[j]=1;}
const isp=new Set(ps),phi=[0n],slots=[];

const rawOrd=46637867960+484948507;
function mp(a,k,m){let r=1;while(k){if(k&1)r=r*a%m;a=a*a%m;k>>=1;}return r;}
let ordSave=0;
for(const p of ps){
 if(p===2||p>32768||[3,5,7,13,1093,3511].includes(p))continue;
 let o=p-1, s=p-1;for(const q of ps){if(q*q>s)break;
  if(s%q===0){while(s%q===0)s/=q;while(o%q===0&&mp(2,o/q,p)===1)o/=q;}}
 if(s>1)while(o%s===0&&mp(2,o/s,p)===1)o/=s;
 const d=p*o;let mask=0;for(let j=0;j<6;j++)if(gcd(d,mods[j])===1)mask|=1<<j;
 const num=gcd(d,M)===1?c:Math.max(covers[mask],forced[mask]-deficit);
 ordSave+=Number(BigInt(S)*BigInt(num)/(BigInt(M)*BigInt(d)));
}
const base=base0-ordSave;
function isqrt(x){if(x<2n)return x;let v=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let y=(v+x/v)/2n;if(y>=v)return v;v=y;}}
for(let h=1;h<=N;h++){
 let v=(1n<<BigInt(h))-1n;for(let d=1;d<h;d++)if(h%d===0){if(v%phi[d])throw Error("cyclotomic");v/=phi[d];}phi[h]=v;
 if(v<P*P)continue;
 for(let p of ps){let k=BigInt(p);while(v%k===0n)v/=k;}
 let count=0,qpow=1n;while(v>=qpow*P*P){qpow*=P*P;count++;}
 if(count&&v<qpow*BigInt(B+1)&&isqrt(v)**2n!==v)count--;
 let mask=0;for(let j=0;j<6;j++)if(gcd(h,mods[j])===1)mask|=1<<j;
 const num=gcd(h,M)===1?M-c:M-Math.max(covers[mask],forced[mask]-deficit);for(let j=0;j<count;j++)slots.push([h,num]);
}
slots.sort((a,b)=>b[1]*a[0]-a[1]*b[0]||a[0]-b[0]);
const weights=slots.map(([h,n])=>Number((BigInt(S)*BigInt(n)+BigInt(M*h)-1n)/BigInt(M*h)));
const pref=[0];for(let w of weights)pref.push(pref.at(-1)+w);
if(!Number.isSafeInteger(pref.at(-1)+base))throw Error('integer range');
const sb=BigInt(S),coef=BigInt(M-c),mb=BigInt(M);
const groups=[];
for(let i=0;i<slots.length;){let h=slots[i][0],j=i+1;
 while(j<slots.length&&slots[j][0]===h)j++;
 if(isp.has(h)&&groups.length<66)groups.push([h,i,j-i,weights[i]]);
 i=j;
}
const unavailable=groups.reduce((s,g)=>s+g[2],0);
const rw=slots.map(([h])=>Number((BigInt(S)+BigInt(h)-1n)/BigInt(h))).sort((a,b)=>b-a);
function improved(m,limit){let count=0,maxLeaf=0,failed=false;
 const [th,tn]=slots[m+unavailable];if(tn*(N+1)<=M*th)throw Error("adjusted tail");
 const hm=slots.map(x=>x[0]).sort((a,b)=>a-b)[m-1];if(hm>N)throw Error("raw tail");
 const raw=rw.slice(0,m).reduce((a,b)=>a+b,0);
 if(raw+46637867960+484948507>=S)throw Error("monotonic");
 function check(depth,num,acc,inv,product){
  if(++count>limit){failed=true;return;}
  let j=m-num,removed=0;
  for(let q=0;q<depth;q++){const [,i,g]=groups[q];if(i>=j)break;j+=g;removed+=pref[i+g]-pref[i];}
  let discount=Number((inv-sb+product)*coef/mb), upper=base+acc+pref[j]-removed-discount;
  if(upper<S){maxLeaf=Math.max(maxLeaf,upper);return;}
  if(depth>=groups.length){failed=true;return;}
  const [hh,i,g,w]=groups[depth],h=BigInt(hh);
  for(let q=Math.min(g,m-num);q>=0;q--){const t=BigInt(q);check(depth+1,num+q,acc+q*w,inv+sb*t/h,product*(h-t)/h);if(failed)return;}
 }
 check(0,0,0,0n,sb);return {m,count,maxLeaf,raw,ordSave,failed};
}
const q=improved(258,1000000);
if(q.failed||q.count!==432713||q.maxLeaf!==999999994752||q.raw!==849089086986||q.ordSave!==4677291301)
 throw Error("certificate");
console.log(q);
```

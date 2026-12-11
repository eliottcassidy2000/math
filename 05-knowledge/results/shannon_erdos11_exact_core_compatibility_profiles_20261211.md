# Erdős #11: conditioning on exact core compatibility gives a \(10^{-3344}\) upper bound

December 11, 2026. The density of exceptions, relative to odd integers, is **below \(10^{-3344}\)**, improving [the six-core phase discount \(10^{-3295}\)](erdos11_six_core_phase_discount_erdos_20261211.md) with the same arithmetic inputs. The pointwise conjecture is not settled.

## Keeping the same core in every phase comparison

Keep the six exponent moduli \(C=(6,20,21,156,364,1755)\), period \(L=49140\), ordinary outside width \(\epsilon=0.047340\), and the bound \(B=6.7\cdot10^{15}\) below which the only Wieferich primes are \(1093,3511\). For all these analytic and arithmetic inputs, and the Haar-to-density identity, use the [previous phase-discount proof](erdos11_six_core_phase_discount_erdos_20261211.md). As there, fill an inactive core row by any predetermined phase; this makes a cover easier, and the observation of the six core rows remains independent of the outside primes.

Let \(D\) be the surviving core set. A bank row is an exponent class. The **compatibility profile** gives one bit per pair of core rows, recording whether their two congruences can hold together. By CRT, a set of rows has nonempty intersection exactly when every pair in it is compatible. Thus its full intersection mass is exactly the reciprocal of the lcm, or zero. In particular \(\rho=\mu(D)\) is completely determined by the profile. There are exactly \(2392\) realizable six-row profiles; the minimum surviving count is the earlier \(35792\) in a period.

For an order \(t\), put \(g=\gcd(t,L)\). The core survival fraction conditional on a given class modulo \(t\) is the fraction conditional on its class modulo \(g\). Add that class as a **seventh row**, used now for conditioning rather than deletion. Given the seven-row profile, the conditional surviving fraction is again exact by inclusion–exclusion, using only compatible subsets of the first six rows that are jointly compatible with the seventh. A compatible subset of lcm \(m\) contributes \((-1)^{|S|}g/\operatorname{lcm}(m,g)\). For each base profile \(b\) and each \(g\), maximize this conditional survivor count \(\sigma/L\) over the admissible seventh-row extensions. This is an exact conditional maximum over phase boards with profile \(b\); it need not be attained simultaneously for several \(g\), and no such assumption is made.

### Why the finite enumeration is exhaustive

At one prime \(p\mid L\) retain each row to the depth at which its modulus has no more \(p\)-digits. At each node of the digit tree, partition the active labeled rows into at most \(p\) nonempty blocks (the next digits). Every such partition is realizable, since each block can be assigned a distinct digit. Rows in different children are now incompatible at this prime, and rows that terminate at the current node impose no more comparisons. Recurse in each child; OR the incompatibility bitmasks from the different primes. This constructs exactly the profiles, no raw search through large residue labels. As illustrations of the global-vs-phase tradeoff, the optimal normalized \(g=2\) profile has global survivor count 36,656 rather than the minimum 35,792; the \(g=4\) one has 35,819.

## Distinct-row product estimate, with bounds adapted to each core

For a concrete six-row choice with profile \(b\), let \(Y_p\) be the measure of \(D\) killed by a new Wieferich row at \(p>B\), zero if inactive. Given the core these random variables are independent, \(\mathbb{E}Y_p=\rho/p^2\), and \(Y_p\le \sigma_{b,g}/(Lt)\). Full coverage requires \(\sum_pY_p\ge h_b=\rho-\epsilon\). As in the previous proof the order \(t\) has at most \(\lfloor(\varphi(t)+1)/105\rfloor\) such prime slots, and \(\sum_{p>B}p^{-2}<8/(105 B)\).

Let \(s_j\) sum the largest \(j\) slot caps for this particular \(b\). The ordered distinct \(k\)-fold product sum on the cover event is at least \(\prod_{j<k}(h_b-s_j)\), while its expectation is at most \((8\rho/(105B))^k\). We may use different \(k\) for different profiles; the resulting upper bound is uniform over the six-row conditioning. The chosen orders \(k\) range from 204 to 213. All selected slots can be taken from \(t\le1000\): the final selected rounded weight is at least \(1/1001\). The first 204 at the worst certified profile give a base-10 exponent about \(3344.931\); the verifier checks \(3344\) by integer arithmetic in all 2392 profiles.

## Replay

The decimal logarithms below only choose a product order to certify. They are not used to justify the inequality. Inclusion–exclusion and all comparisons of phase counts are exact integers; the bound on \(\sigma\) for each profile is discrete maximization.

~~~javascript

const L=49140,C=[6,20,21,156,364,1755], ps=[2,3,5,7,13];
const eps=47340,scale=1e6, rho0=35792;
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;},lcm=(a,b)=>a*b/gcd(a,b);
const eb=Array.from({length:7},()=>Array(7).fill(0));let k=0;
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)eb[i][j]=eb[j][i]=1<<(k++);
const subset=Array.from({length:64},(_,s)=>{
 let a=1,mask=0,b=0,sign=1;
 for(let i=0;i<6;i++)if(s>>i&1){a=lcm(a,C[i]);b|=eb[i][6];sign=-sign;for(let j=0;j<i;j++)if(s>>j&1)mask|=eb[j][i];}
 return [a,mask,b,sign];
});
function primeMasks(p,g){
 const depths=[...C,g].map(m=>{let a=0;while(m%p===0){m/=p;a++;}return a;});
 const memo=new Map();
 function f(ids,t){
   ids=ids.filter(i=>depths[i]>=t);if(ids.length<2)return [0];
   const key=ids.reduce((x,i)=>x|(1<<i),0)+128*t;if(memo.has(key))return memo.get(key);
   const res=new Set(),parts=[];
   function split(j,cross){
     if(j===ids.length){let rr=[cross];for(const block of parts){const next=f(block,t+1);rr=rr.flatMap(x=>next.map(y=>x|y));}for(const r of rr)res.add(r);return;}
     const i=ids[j];
     for(let b=0;b<parts.length && b<p;b++){let x=cross;for(let o=0;o<parts.length;o++)if(o!==b)for(const h of parts[o])x|=eb[i][h];parts[b].push(i);split(j+1,x);parts[b].pop();}
     if(parts.length<p){let x=cross;for(const block of parts)for(const h of block)x|=eb[i][h];parts.push([i]);split(j+1,x);parts.pop();}
   }
   split(0,0);const out=[...res];memo.set(key,out);return out;
 }
 return f([0,1,2,3,4,5,6],1);
}
function gcap(g){
 let masks=[0];
 for(const p of ps){const pl=primeMasks(p,g), out=new Set();for(const x of masks)for(const y of pl)out.add(x|y);masks=[...out];}
 const tab=subset.map(([m,a,b,s])=>[a,b,s*L/m,s*L*g/lcm(m,g)]);
  const by=new Map();const baseBits=(1<<21)-1 ^ eb.reduce((b,x,i)=>i===6?b:b|x[6],0);
 for(const mask of masks){
   let rho=0,sigma=0;for(const [a,b,c,d] of tab)if(!(a&mask)){rho+=c;if(!(b&mask))sigma+=d;}
   const bmask=mask & baseBits; let b=by.get(bmask); if(!b||sigma>b[1])by.set(bmask,[rho,sigma]);
 }
 return by;
}

const B=6700000000000000n,M=10n**15n, N=1000;
const phi=Array.from({length:N+1},(_,i)=>i);
for(let p=2;p<=N;p++)if(phi[p]===p)for(let j=p;j<=N;j+=p)phi[j]-=phi[j]/p;
const ts=[];for(let t=2;t<=N;t++)if(phi[t]+1>=105)ts.push([t,gcd(t,L),Math.floor((phi[t]+1)/105)]);
const grams=new Map([...new Set(ts.map(x=>x[1]))].map(g=>[g,gcap(g)]));
const base=gcap(1);
const rows=[];
for(const [id,[rho]] of base){
 const loH=BigInt(rho*scale-eps*L)*M/(BigInt(L)*BigInt(scale));
 const slots=[];
 for(const [t,g,r] of ts){const a=grams.get(g).get(id);if(!a||a[0]!==rho)throw Error("profile");
  const den=BigInt(L*t), w=Number((M*BigInt(a[1])+den-1n)/den);if(!w)continue;
  for(let j=0;j<r;j++)slots.push(w);}
 slots.sort((a,b)=>b-a);
 let part=0,val=0,k=0,bestlog=0,bestk=0;
 for(const w of slots){const gap=Number(loH)-part;if(gap<=0)break;part+=w;val+=Math.log10(105*Number(B)*L/(8*rho))+Math.log10(gap/Number(M));k++;
  if(val>bestlog){bestlog=val;bestk=k;}
 }
 if(BigInt(slots[bestk-1])*BigInt(N+1)<M)throw Error("tail "+id);
 rows.push({id,rho,bestlog,bestk,chosen:slots.slice(0,bestk)});
}
rows.sort((a,b)=>a.bestlog-b.bestlog);const E=3344; if(base.size!==2392 || grams.size!==66)throw Error('profile census');
for(const v of rows){const loH=BigInt(v.rho*scale-eps*L)*M/(BigInt(L)*BigInt(scale));let s=0n,den=1n;for(const w of v.chosen){if(s>=loH)throw Error("cap");den*=loH-s;s+=BigInt(w);}
 const k=BigInt(v.bestk);
 if((8n*BigInt(v.rho)*M)**k*10n**BigInt(E)>=(105n*B*BigInt(L))**k*den)throw Error("exponent");}
console.log([E,rows.slice(0,8).map(({chosen,...r})=>r),base.size,grams.size,[Math.min(...rows.map(x=>x.bestk)),Math.max(...rows.map(x=>x.bestk))]]);
~~~

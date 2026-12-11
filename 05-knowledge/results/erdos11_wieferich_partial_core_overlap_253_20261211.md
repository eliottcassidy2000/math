# Erdős #11: partial core overlap raises the finite-cover barrier to 253 new Wieferich primes

**Proved by an exact finite certificate.** Any one-row-per-prime exponent cover of the type used in [Granville–Soundararajan](https://dms.umontreal.ca/~andrew/PDF/wieferich.pdf) needs at least **253 distinct base-two Wieferich primes besides 1093 and 3511**. The previous [cyclotomic capacity certificate](erdos11_wieferich_cyclotomic_capacity_230_20261211.md) gave 230. Neither result excludes an isolated counterexample to the squarefree-plus-power-of-two conjecture.

## A new row cannot ignore the coprime part of the old board

Take the six core orders \(d\in\{6,20,21,156,364,1755\}\) with period \(M=49140\) and density at most \(C_0=13348/M\), from [the six-row core note](shannon_erdos11_wieferich_cover_core_20261211.md). For a new order \(h\) not coprime to \(M\), keep the subset \(D_h\) of old rows with \(\gcd(d,h)=1\). Conditional on the chosen new residue modulo \(h\), those old rows still have their ordinary union density, regardless of their original residues. And that union is **minimized** by aligning all their residues at zero.

For the alignment claim, use prime-power coordinates modulo the common period. Each congruence row is a product of prefix cylinders in these coordinates. Change one coordinate by setting every row's fixed prefix there to the all-zero prefix of the same depth. For fixed values of the other coordinates the active rows do not change; their one-coordinate union now consists of nested cylinders, hence has size exactly the largest cylinder and no more than before. Iterate over the coordinates. This works for non-coprime orders, without assuming statistical independence.

Let \(m_h\) be the integer count of aligned union residues from \(D_h\) modulo \(M\). The incremental coverage of a non-coprime new row is therefore at most \((1-m_h/M)/h\). This is a discount for only the part of the old board the new row provably sees, rather than treating non-coprime rows as having zero guaranteed overlap. If fewer than all six old rows were used, we can add missing core rows for the bound; this never shrinks the covered set.

For the new rows coprime to \(M\), their **joint union** is independent of the core, so keep the original budget \(C_0+(1-C_0)\mu(\text{coprime union})\) and the [distinct-prime CRT discount](erdos11_wieferich_cyclotomic_capacity_230_20261211.md). Justify the substitution of \(C_0\) before bounding the coprime union numerically, since its true density is at most one. The other ordinary primes and their tail are counted as in the earlier certificate.

## Exact replay and rounding

The capacity test is inherited, using the [published Dorais–Klyve search](https://cs.uwaterloo.ca/journals/JIS/VOL14/Klyve/klyve3.html) to \(6.7\cdot10^{15}\). Compute capacities for orders through 1400 by stripping small factors from \(\Phi_h(2)\), charging a squared factor for each prospective Wieferich prime, and using the nonsquare remainder gap. Higher orders have weight at most \(1/1401\). The replay verifies they cannot enter any maximizing 252-slot upper bound, even after the possible first-slot deletions. Among the highest-weight prime-order first slots, branch on whether the order occurs, allowing any later slots to stay in an absent branch as a harmless overcount. A present order contributes once to the certain CRT discount. All leaf upper bounds are below one; the largest is \(999999932372/10^{12}\). The proof needs neither actual values nor a conjectural distribution of unknown Wieferich primes.

The replay uses BigInt for cyclotomic integers and directed rounding, and checks that the summed integer weights fit in exact JavaScript integers. In the discount, truncation for a negative provisional value is harmless because the true discount is nonnegative.

~~~js
const N=1400,S=1000000000000,M=49140,c=13348,P=6700000000000000n,B=65536,base=Number((BigInt(S)*BigInt(c)+BigInt(M)-1n)/BigInt(M))+46637867960+484948507;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
const mods=[6,20,21,156,364,1755],covers=[];
for(let mask=0;mask<64;mask++){let cnt=0;for(let i=0;i<M;i++)if(mods.some((x,k)=>((mask>>>k)&1)&&i%x===0))cnt++;covers[mask]=cnt;}
const ps=[],comp=new Uint8Array(B+1);for(let p=2;p<=B;p++)if(!comp[p]){ps.push(p);for(let j=p*p;j<=B;j+=p)comp[j]=1;}
const isp=new Set(ps),phi=[0n],slots=[];
function isqrt(x){if(x<2n)return x;let v=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let y=(v+x/v)/2n;if(y>=v)return v;v=y;}}
for(let h=1;h<=N;h++){
 let v=(1n<<BigInt(h))-1n;for(let d=1;d<h;d++)if(h%d===0){if(v%phi[d])throw Error("cyclotomic");v/=phi[d];}phi[h]=v;
 if(v<P*P)continue;
 for(let p of ps){let k=BigInt(p);while(v%k===0n)v/=k;}
 let count=0,qpow=1n;while(v>=qpow*P*P){qpow*=P*P;count++;}
 if(count&&v<qpow*BigInt(B+1)&&isqrt(v)**2n!==v)count--;
 let mask=0;for(let j=0;j<6;j++)if(gcd(h,mods[j])===1)mask|=1<<j;
 const num=gcd(h,M)===1?M-c:M-covers[mask];for(let j=0;j<count;j++)slots.push([h,num]);
}
slots.sort((a,b)=>b[1]*a[0]-a[1]*b[0]||a[0]-b[0]);
const weights=slots.map(([h,n])=>Number((BigInt(S)*BigInt(n)+BigInt(M*h)-1n)/BigInt(M*h)));
const pref=[0];for(let w of weights)pref.push(pref.at(-1)+w);
if(!Number.isSafeInteger(pref.at(-1)+base))throw Error('integer range');
const first=[],seen=new Set();for(let i=0;i<slots.length;i++){let h=slots[i][0];if(isp.has(h)&&!seen.has(h)){if(gcd(h,M)!==1)throw Error("core");seen.add(h);first.push([h,i]);if(first.length===62)break;}}
const sb=BigInt(S),coef=BigInt(M-c),mb=BigInt(M);
function trial(m,limit){let missing=[],count=0,maxLeaf=0,failed=false;
 let [hh,nn]=slots[m+first.length];if(nn*(N+1)<=M*hh)throw Error("tail");
 function check(depth,inv,product){if(++count>limit){failed=true;return;}let j=m, removed=0;for(let i of missing){if(i>=j)break;j++;removed+=weights[i];}
 let discount=Number((inv-sb+product)*coef/mb), upper=base+pref[j]-removed-discount;
 if(upper<S){maxLeaf=Math.max(maxLeaf,upper);return;}
 if(depth>=first.length){failed=true;return;}
 let [hh,i]=first[depth],h=BigInt(hh);
 check(depth+1,inv+sb/h,product*(h-1n)/h);if(failed)return;
 missing.push(i);check(depth+1,inv,product);missing.pop();
 }check(0,0n,sb);return {m,count,maxLeaf,failed};
}
const z=trial(252,2000000);
if(z.failed||z.count!==31067||z.maxLeaf!==999999932372)throw Error("certificate");
console.log(z);
~~~

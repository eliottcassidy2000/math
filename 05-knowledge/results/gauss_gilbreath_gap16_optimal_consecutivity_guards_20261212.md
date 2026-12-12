# Exact CRT guard cost for the 80 gap-16 boundary words

December 12, 2026. All statements here are finite congruence and covering statements. They do not assert the existence of any of these 101-prime patterns.

For each word in the [depth-99 bank](https://github.com/eliottcassidy2000/math/commit/3ce76c98b9162d2701a92125ef936483391294c4), first install the singleton missing-residue congruences already forced by the marked sites. As in [Kaczynski's closure and greedy certificate](https://github.com/eliottcassidy2000/math/commit/4d27d48f64114992fd8ce16c587ced31363552bf), keep one legal start residue per additional prime, with the goal of forcing every unmarked odd site composite. **The minimum additional count is exactly 22 for 50 words and 23 for the other 30.** Including the forced odd primes, the exact counts are 34 for 32 words, 35 for 42 words, and 36 for 6 words in this fixed-base model. The exhibited optimal certificates use primes at most 463 and full moduli (including 2) of 61 to 67 digits. The secondary optimum for largest prime is computed below; we do not claim to minimize the modulus.

| Forced odd primes | Free sites after installing them | Optimal new primes | Words |
|---:|---:|---:|---:|
| 12 | 52 | 22 | 32 |
| 12 | 52 | 23 | 24 |
| 13 | 50 | 22 | 18 |
| 13 | 50 | 23 | 6 |

Here a prime guard is a single congruence making an entire skipped residue class divisible by that prime. Different guards have distinct prime moduli. Very small starts equal to one of the guard primes are immaterial: a certificate promises forced compositeness for sufficiently large starts in its progression.

## Exact reduction

In half-offset coordinates the word lives on [0,473]. At a prime q, only residues missing at all marked sites are legal. Their intersections with the free-site set U are the classes that can be covered. Any class with two or more sites uses q≤473 because it divides a nonzero difference of sites. So **all** possible nonsingleton options, not just those of the greedy 379 cutoff, are generated in a finite range. Singletons can always use distinct fresh primes above 473.

Enumerate every choice of a free-site class of size at least three at each prime, or no such class at that prime. Call the resulting union B and the number of chosen classes k. The remaining n−|B| sites can be covered at most two at a time, unless we are on one of the separately enumerated large-class choices. Thus every certificate from this choice uses at least

    k + ceil((n−|B|)/2)

new primes. Equivalently, the initial lower bound optimizes |B|−2k. In the exact test, for a proposed budget h, just skip choices with |B|−2k < n−2h.

For a surviving large-class choice, the remaining exact optimization is a matching on the uncovered sites, with colors given by unused guard primes. A permitted pair uses one color, and at most one pair uses each color. Remaining singletons use fresh colors. Matching pairs can be taken from any residue class at an unused prime, even if the class actually covers other sites: those extra forced composites do no harm. Conversely every cover supplies such a matching by assigning each still uncovered site to just one selected pair-or-singleton class. The recursion always branches on the uncovered site with the fewest eligible partners; it tries all eligible pairs and also the singleton if the budget allows it. There is no search cutoff. For 10 words the aggregate lower bound is 22 but the colored matching rejects all 22-prime solutions; their optimum is 23. The distinction is therefore not determined only by how many sites the large residue groups can cover.

Choose the forced and optimal new residues, set the actual start to −2 times each chosen half-offset residue at its corresponding prime, and impose oddness. CRT gives the advertised progression. Every marked linear form remains admissible and every skipped site is forced composite. As before, converting this to actual prime blocks would require Dickson, not just the congruence optimization.

## Replay

Use the Markdown source of the [80-word bank](https://github.com/eliottcassidy2000/math/blob/3ce76c98b9162d2701a92125ef936483391294c4/05-knowledge/results/gauss_gilbreath_gap16_depth99_two_start_classes_and_prime_sieve_20261212.md) as the string `source`. The code checks all 80 certificates and all cheaper options in the fixed-base model.

```js
function guardMin(F,U,G){
 const n=U.length,large=G.filter(([q,R])=>R.some(([,a])=>a.length>=3)).map(([q,R])=>[q,R.filter(([,a])=>a.length>=3)]),pc=x=>{let s=0;for(;x;x&=x-1n)s++;return s;};
 const L=large.map(([q,R])=>[q,R.map(([r,t])=>[r,t,t.reduce((s,i)=>s|1n<<BigInt(i),0n)])]);
 let M=0,good=[];
 function all(i,B,k,used){if(i===L.length){let g=pc(B)-2*k;if(g>M)M=g;good.push([B,k,used.slice(),g]);return;}
  all(i+1,B,k,used);let [q,R]=L[i];for(const [r,t,W]of R){used.push([q,r,t]);all(i+1,B|W,k+1,used);used.pop();}
 }
 all(0,0n,0,[]);
 const h0=Math.ceil((n-M)/2),full=(1n<<BigInt(n))-1n;
 const opts=Array.from({length:n},()=>[]),pbits=new Map(G.map(([q],i)=>[q,1n<<BigInt(i)]));
 for(let [q,R]of G)for(let [r,t]of R)for(let i=0;i<t.length;i++)for(let j=i+1;j<t.length;j++){opts[t[i]].push([t[j],pbits.get(q),q,r]);opts[t[j]].push([t[i],pbits.get(q),q,r]);}
 let calls=0;
 for(let h=h0;h<=h0+4;h++) for(const [B,k,S,g]of good){if(g<n-2*h)continue;
  const start=full^B,slack=2*(h-k)-pc(start);if(slack<0)continue;
  const cols=S.reduce((r,[q])=>r|pbits.get(q),0n),sol=[];
  function go(V,C,s){
   if(!V)return true;calls++;
   let idx=-1,best=null;
   for(let i=0;i<n;i++)if(V>>BigInt(i)&1n){
    let r=opts[i].filter(([j,b])=>(V>>BigInt(j)&1n)&&!(b&C));if(best===null||r.length<best.length){idx=i;best=r;}
    if(!r.length)break;
   }
   let x=V^(1n<<BigInt(idx));
   for(let [j,b,q,r]of best){sol.push([q,r,[idx,j]]);if(go(x^(1n<<BigInt(j)),C|b,s))return true;sol.pop();}
   if(s){sol.push([null,null,[idx]]);if(go(x,C,s-1))return true;sol.pop();}
   return false;
  }
  if(go(start,cols,slack))return {lower:h0,opt:h,calls,M,cert:S.concat(sol).map(([q,r,t])=>[q,r,t.map(i=>U[i])]),base:F.length,free:n};

 }
 return {lower:h0,calls,M,base:F.length,free:n};
}
const P=[];for(let p=3;p<=550;p+=2)if(P.every(q=>p%q))P.push(p);
function build(w){
 const X=[0];for(let g of w)X.push(X.at(-1)+Number(g));
 const avoid=P.map(q=>[q,new Set(X.map(x=>x%q))]);
 const F=avoid.filter(([q,A])=>A.size===q-1).map(([q,A])=>[q,Array.from({length:q},(_,i)=>i).find(i=>!A.has(i))]);
 const marked=new Set(X);
 const U=Array.from({length:474},(_,i)=>i).filter(i=>!marked.has(i)&&!F.some(([q,r])=>i%q===r));
 const G=[];for(let [q,S]of avoid)if(q<=473&&S.size!==q-1){
  const R=new Map();for(let i=0;i<U.length;i++){const r=U[i]%q;if(S.has(r))continue;if(!R.has(r))R.set(r,[]);R.get(r).push(i);}
  const T=[...R].filter(([,A])=>A.length>1);if(T.length)G.push([q,T]);
 }
 return {X,F,U,G};
}
const words=[...source.matchAll(/"([1-8]{100})"/g)].map(x=>x[1]);
if(words.length!==80||new Set(words).size!==80)throw Error("source words");
const hist={};let lo=Infinity,hi=0,top=0,maxcalls=0;
for(const w of words){
 const {X,F,U,G}=build(w),res=guardMin(F,U,G);
 if(!res.opt)throw Error("optimum");
 const big=P.filter(q=>q>473);let i=0;
 const chosen=F.concat(res.cert.map(([q,r,A])=>q===null?[big[i],A[0]%big[i++]]:[q,r]));
 const key=[F.length,U.length,res.opt].join();hist[key]=(hist[key]??0)+1;
 if(res.opt+F.length!==chosen.length||new Set(chosen.map(a=>a[0])).size!==chosen.length||
    X.some(x=>chosen.some(([q,r])=>x%q===r))||
    Array.from({length:474},(_,x)=>x).some(x=>!X.includes(x)&&!chosen.some(([q,r])=>x%q===r)))throw Error("invalid cover");
 const d=(2n*chosen.reduce((r,[q])=>r*BigInt(q),1n)).toString().length;
 lo=Math.min(lo,d);hi=Math.max(hi,d);top=Math.max(top,...chosen.map(x=>x[0]));maxcalls=Math.max(maxcalls,res.calls);
}
if(hist["13,50,22"]!==18||hist["13,50,23"]!==6||hist["12,52,22"]!==32||hist["12,52,23"]!==24||
   lo!==61||hi!==67||top!==463||maxcalls!==728)throw Error("census");
console.log({hist,lo,hi,top,maxcalls});
```

## Secondary optimum: the largest allowed prime

Among certificates with the smallest count, the least possible largest prime is between 229 and 421. Precisely eight of the 80 words require 421 to achieve the optimal count, so a universal cap of 379 is not compatible with count optimality. The full distribution, indexed by largest prime, is

    229:4, 239:2, 271:20, 277:10, 283:2, 307:2,
    313:12, 331:12, 367:6, 379:2, 421:8.

To certify a proposed cap, keep only classes whose primes meet the cap, including the singleton choices. The matching recursion now spends a distinct allowed prime even on a singleton. For each word the replay finds a certificate at the stated cap and exhausts the preceding prime without a solution at the optimal count. Monotonicity in the cap then excludes all smaller caps. This optimizes the maximum prime, not the product of the primes. The certificates found at these caps use 61 to 66 modulus digits.

### Cap replay

Append this to the preceding script. The exact count result remains unchecked here only if the preceding replay is removed; both should run together.

```js
function guardMinCapped(F,U,G,PS,top=Infinity,target=null){
 G=G.filter(([p])=>p<=top); PS=PS.filter(([p])=>p<=top);
 const n=U.length,large=G.filter(([q,R])=>R.some(([,a])=>a.length>=3)).map(([q,R])=>[q,R.filter(([,a])=>a.length>=3)]),pc=x=>{let s=0;for(;x;x&=x-1n)s++;return s;};
 const L=large.map(([q,R])=>[q,R.map(([r,t])=>[r,t,t.reduce((s,i)=>s|1n<<BigInt(i),0n)])]);
 let M=0,good=[];
 function all(i,B,k,used){if(i===L.length){let g=pc(B)-2*k;if(g>M)M=g;good.push([B,k,used.slice(),g]);return;}
  all(i+1,B,k,used);let [q,R]=L[i];for(const [r,t,W]of R){used.push([q,r,t]);all(i+1,B|W,k+1,used);used.pop();}
 }
 all(0,0n,0,[]);
 const h0=Math.ceil((n-M)/2),full=(1n<<BigInt(n))-1n;
 const opts=Array.from({length:n},()=>[]),pbits=new Map(PS.map(([q],i)=>[q,1n<<BigInt(i)]));
 const single=U.map(x=>PS.flatMap(([q,A])=>!A.has(x%q)?[[q,x%q,pbits.get(q)]]:[]));
 for(let [q,R]of G)for(let [r,t]of R)for(let i=0;i<t.length;i++)for(let j=i+1;j<t.length;j++){opts[t[i]].push([t[j],pbits.get(q),q,r]);opts[t[j]].push([t[i],pbits.get(q),q,r]);}
 let calls=0;
 for(let h=h0;h<=(target??h0+4);h++) for(const [B,k,S,g]of good){if(g<n-2*h)continue;
  const start=full^B,slack=2*(h-k)-pc(start);if(slack<0)continue;
  const cols=S.reduce((r,[q])=>r|pbits.get(q),0n),sol=[];
  function go(V,C,s){
   if(!V)return true;calls++;
   let idx=-1,best=null;
   for(let i=0;i<n;i++)if(V>>BigInt(i)&1n){
    let r=opts[i].filter(([j,b])=>(V>>BigInt(j)&1n)&&!(b&C));if(best===null||r.length<best.length){idx=i;best=r;}
    if(!r.length)break;
   }
   let x=V^(1n<<BigInt(idx));
   for(let [j,b,q,r]of best){sol.push([q,r,[idx,j]]);if(go(x^(1n<<BigInt(j)),C|b,s))return true;sol.pop();}
   if(s)for(let [q,r,b]of single[idx])if(!(b&C)){sol.push([q,r,[idx]]);if(go(x,C|b,s-1))return true;sol.pop();}
   return false;
  }
  if(go(start,cols,slack))return {lower:h0,opt:h,calls,M,cert:S.concat(sol).map(([q,r,t])=>[q,r,t.map(i=>U[i])]),base:F.length,free:n};

 }
 return {lower:h0,calls,M,base:F.length,free:n};
}
const declared=[271,271,239,367,271,307,313,313,313,229,277,229,331,271,271,271,271,277,271,313,331,421,367,421,271,379,271,421,277,367,283,421,313,277,331,331,313,277,331,331,331,313,421,229,331,271,421,313,421,367,277,277,367,229,277,271,379,307,421,271,331,271,283,277,331,271,271,313,367,239,313,271,277,313,313,331,271,271,331,271];
const caps={};let dmin=Infinity,dmax=0;
for(const [i,w] of words.entries()){
 const {X,F,U,G}=build(w),cost=guardMin(F,U,G).opt,q=declared[i],prev=P[P.indexOf(q)-1];
 const choices=P.filter(p=>!F.some(([r])=>p===r)).map(p=>[p,new Set(X.map(x=>x%p))]);
 if(guardMinCapped(F,U,G,choices,prev,cost).cert)throw Error("cheaper cap");
 const z=guardMinCapped(F,U,G,choices,q,cost);
 if(!z.cert)throw Error("missing cap");
 const cert=F.concat(z.cert.map(x=>x.slice(0,2)));
 if(cert.length!==F.length+cost||new Set(cert.map(x=>x[0])).size!==cert.length||
    X.some(x=>cert.some(([p,a])=>x%p===a))||U.some(x=>!cert.some(([p,a])=>x%p===a)))
  throw Error("bad cap certificate");
 const d=(2n*cert.reduce((s,[p])=>s*BigInt(p),1n)).toString().length;
 dmin=Math.min(dmin,d);dmax=Math.max(dmax,d);caps[q]=(caps[q]??0)+1;
}
if(dmin!==61||dmax!==66)throw Error("digits");
console.log({caps,dmin,dmax});
```

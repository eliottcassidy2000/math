# Exact free synchronous prime wheel for the seven-gap twins

The [previous fixed-start wheel](https://github.com/eliottcassidy2000/math/blob/ea525d57e9dfa3ab630dd1cd93587d8251dd9252/research/cauchy-gilbreath-seven-gap-noisy-swap-synchronous-translation.md) uses ten prime guards for the equal-inventory windows starting at 2129507 and 467627. Keep their relative separation fixed but let the common translation T have a free residue. By a prime guard we mean a fixed prime that divides a particular interloper in every member of the progression, without identically dividing any of the 16 required prime forms.

* Exactly eight guards are needed with free residue, counting 2.
* The least modulus is 53,789,190, with an optimal class T=23,658,390 mod 53,789,190. This is more than 6,000 times smaller than the fixed-start modulus.
* The given free class has no joint prime realization with all required prime sites between the representatives at k=0 and 10^15: primes through 15,000 alone reject every k=0,...,18,591,095. The class remains admissible, so the infinitude claim is conditional, not contradicted by this scan.

**Why the search is complete.** Every T has to be even for the marked odd sites to be prime above 2. This forces the even interlopers composite and leaves thirty odd interlopers. Each odd p can supply one class of guarded interlopers, with any residue hitting a marked site prohibited. For p>=19 no class has three interlopers: the gcd of the differences of any three has no prime divisor >=19. Exhaust the 2,880 choices (including omission) at 3,5,7,11,13,17. For a selection of j primes the maximum number covered with six total odd primes is at most the union size plus 2(6-j); the largest such bound is 29. This proves seven odd guards necessary without any upper bound on the primes.

To prove the least modulus, it suffices to enumerate squarefree odd parts at most 26,894,595 with at least seven primes. A prime factor is at most 26,894,595/(3·5·7·11·13·17), because there are at least six other factors. There are only 139 subsets to check. Each is an exact cover-by-residues test with at most one residue per prime. The only successful prime set in this range is {3,5,7,13,17,19,61}. Their interloper residues, in order, are (0,0,0,11,0,11,33); the translation negates each residue. Squarefree moduli suffice since a fixed ordinary prime divisor only needs one residue modulo that prime. Minimality here concerns fixed prime guards, not arbitrary compositeness certificates.

**Replay (JavaScript).**

```js
const assert=x=>{if(!x)throw Error("audit")};
const A=[2129507,467627], offsets=[
 [0,2,6,14,20,30,42,44],[0,2,6,14,24,30,42,44]];
const H=[],C=[];
for(let i=0;i<2;i++)for(let h=0;h<=44;h+=2)
 (offsets[i].includes(h)?H:C).push(A[i]+h);
const F=(1<<30)-1;
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const gcd=(a,b)=>b?gcd(b,a%b):a;
function opts(p) {
 const bad=new Set(H.map(h=>h%p)),o={};
 C.forEach((x,i)=>{const r=x%p;if(!bad.has(r))o[r]=(o[r]??0)|(1<<i);});
 return Object.entries(o).map(([r,m])=>[+r,m]);
}
for(let i=0;i<30;i++)for(let j=i+1;j<30;j++)for(let k=j+1;k<30;k++){
 let g=gcd(Math.abs(C[i]-C[j]),Math.abs(C[i]-C[k]));
 for(const p of [2,3,5,7,11,13,17])while(g%p===0)g/=p;
 assert(g===1);
}
const low=[3,5,7,11,13,17].map(p=>[0,...opts(p).map(x=>x[1])]);
let count=0,max=0;
function six(i,m,n){
 if(i===6){count++;max=Math.max(max,pop(m)+2*(6-n));return;}
 for(const b of low[i])six(i+1,m|b,n+!!b);
}
six(0,0,0);assert(count===2880&&max===29);
const B=26894595,ps=[];
for(let p=3;p<=B/255255;p+=2)
 if(!ps.some(q=>q*q<=p&&p%q===0))ps.push(p);
const P=ps.map(opts);let tested=0,found=[];
function cover(I,j=0,m=0){
 if(m===F)return true;
 if(j===I.length)return false;
 let reach=0;
 for(const i of I.slice(j))reach+=Math.max(0,...P[i].map(([,b])=>pop(b&~m)));
 if(reach<pop(F^m))return false;
 return P[I[j]].some(([,b])=>(b&~m)&&cover(I,j+1,m|b));
}
function sets(i,m,I){
 if(I.length>=7){tested++;if(cover(I)){found.push(I.map(i=>ps[i]).join());return;}}
 const need=Math.max(1,7-I.length);
 for(let j=i;j+need<=ps.length;j++){
  let b=m;for(let x=0;x<need;x++)b*=ps[j+x];if(b>B)break;
  sets(j+1,m*ps[j],[...I,j]);
 }
}
sets(0,1,[]);assert(tested===139&&String(found)==="3,5,7,13,17,19,61");
const T=23658390,M=2*B,chosen=[2,3,5,7,13,17,19,61];
assert(chosen.reduce((a,b)=>a*b,1)===M&&T%2===0);
assert(C.every(c=>chosen.some(p=>(c+T)%p===0&&c+T>p)));
assert(chosen.every(p=>H.every(h=>(h+T)%p!==0)));
assert([2,3,5,7,11,13].every(p=>new Set(H.map(h=>h%p)).size<p));
const K=Math.floor((10**15-T-Math.max(...H))/M);
assert(K===18591095);
const seen=new Uint8Array(K+1), primes=[];
for(let p=2;p<=15000;p++){
 if(primes.some(q=>q*q<=p&&p%q===0))continue;
 primes.push(p);if(M%p===0)continue;
 let inv=1;while((M%p)*inv%p!==1)inv++;
 for(const r of new Set(H.map(x=>((p-(x+T)%p)*inv)%p)))
  for(let k=r;k<=K;k+=p)seen[k]=1;
}
assert(seen.every(Boolean));
```

Compare the [depth-nine movable vs fixed guard wheel](https://github.com/eliottcassidy2000/math/blob/85bcf162b815960efffde395161d2f0fa272d339/research/gilbreath-depth-nine-exact-common-guard-wheel.md): same distinction, here with a single translation shared by two *different* gap words and a sharp guard count as well as a least modulus.

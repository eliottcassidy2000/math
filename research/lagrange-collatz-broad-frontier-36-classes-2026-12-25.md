# Broadening the ordinary Collatz frontier: 36 reserve classes

2026-12-25. Apply the old dyadic compiler and the named forward-root overlay to the **36 largest remaining reserve classes not yet compiled**, ranked by the mass in [Shannon’s original reserve ledger](https://github.com/eliottcassidy2000/each-problem/commit/ab58832124e58c491b0fc93a51f44260965b47e8), with ties by smaller m. This disjoint expansion drops the upper density of undispatched odd-start profiles to **0.7049012899%**, a further reduction of about 0.01450 percentage points from the broad expansion itself. It does not bound the density of divergent orbits.

Exclude the classes already in the [35-class ledger](https://github.com/eliottcassidy2000/each-problem/commit/18112f7399e83d27e3c26f9044f63f5335302afb), including the [deeper replacements](https://github.com/eliottcassidy2000/each-problem/commit/643a538dead323320cafb6f6faf22a14ecedbd4a), and exclude the separately compiled (3,2) class. Exactly as in Shannon's classification, keep only 2≤v<V_m, ignoring odd v for which the smaller-witness inequality holds uniformly. If that inequality holds on an even reserve, half the class is kept by the old second-seam gate. The sorted key is m+v+flag since the filtered parent mass is 1/(3·2^(m+v)).

For each row apply the literal affine forward/reverse compiler with D=15, reverse depth G=14 and forward ceiling 100, preserving the old even half-gate on every unresolved leaf. Then apply the [all-forced-prefix ternary overlay](https://github.com/eliottcassidy2000/math/commit/1c0f4c6783eff7abd6af996d1e1faa034eb78cb8) to its old fixed prefix, with reverse horizon 28. The residues are exact on the physical orbit. The dyadic sieve and the ternary bank are composed by CRT, with no orbit-independence assumption. All new rows previously had only the general ternary root-0/1/2 bank.

Rows are m, v, old-half-flag, q0, new-bad2, undecided before the half-gate, new union ternary numerator over 3^18 (including the prior n=2 mod 3 gate).

```
10 3 0 1 28242 14121 195446118
11 2 0 7 55092 27546 195446118
6 8 0 105 20744 10372 196718330
7 7 0 163 6512 3256 195923575
8 6 0 33 36154 18077 195923575
9 5 0 43 19306 9653 195446118
10 4 0 9 49478 24739 195446118
11 3 0 11 36218 18109 195446118
12 2 0 5 58490 29245 194513051
4 10 1 1201 6508 3256 196905323
7 8 0 35 25622 12811 195923575
8 7 0 225 8912 4456 195923575
9 6 0 11 40636 20318 195446118
10 5 0 57 25150 12575 195446118
11 4 0 3 52818 26409 195446118
12 3 0 9 40540 20270 194513051
13 2 0 7 60154 30077 194513051
5 10 1 1083 8848 4428 196718330
6 10 0 361 16338 8169 196718330
7 9 0 291 4632 2316 195923575
8 8 0 353 31486 15743 195923575
9 7 0 75 15482 7741 195446118
10 6 0 89 45942 22971 195446118
11 5 0 19 31486 15743 195446118
12 4 0 1 56112 28056 194513051
13 3 0 3 45544 22772 194513051
14 2 0 5 61978 30989 194513051
7 10 0 803 22038 11019 195923575
8 9 0 97 7016 3508 195923575
9 8 0 459 37670 18835 195446118
10 7 0 25 20434 10217 195446118
11 6 0 115 50712 25356 195446118
12 5 0 49 37644 18822 194513051
13 4 0 11 59100 29550 194513051
14 3 0 1 50272 25136 194513051
15 2 0 7 63244 31622 192243878
```

## Exact accounting

Write P=3^18 and N=185959727 for the old root-0/1/2 union count, which includes n=2 mod 3. For a new row with flag p, the old unaccepted dyadic numerator was F=2^(16−p) and the new numerator is B=new-bad2. The additional reduction is

    [F(P−N) − B(P−A)] / (2^(m+v+17)P),

where A is the new ternary numerator. This follows by applying the complement factor 3(P−A)/(2P) to the filtered weight B/(3·2^(m+v+16)). Equivalently split into the independent bookkeeping gains (F−B)(P−N) and B(A−N); one applies to dyadic deletions with the *old* ternary bank and the other to the *surviving* dyadic mass with the new ternary increment.

Over denominator 2^34·3^18 the 36 gains sum to 964809154151232, of which 916120654511180 is dyadic and 48688499640052 is the new named-root increment. The same rows accounted for upper mass 0.0002955658364 before either new operation and now account for 0.0001506089080. Across those rows the new compiler and marks eliminate slightly under half of the previously undecided mass.

Start from the [three-bit two-rail ledger](https://github.com/eliottcassidy2000/math/commit/93e88e43833fe6530fa8bbd696e5530934695eb0). Independently add only the **other ten** deep rails from [the two-bit peer table](https://github.com/eliottcassidy2000/each-problem/commit/c2159aeb1fc4afc0d99ede7f321aff696fe2c386): their dot product is 312164307664 over the same denominator. Do not add its first two rows since those are already subsumed by the three-bit result. The final upper fraction is

    113438478158183578379699629382667230347441 /
    16092817503733813947007961914233236647575552.

## Replay

For the table below the old reserve selection can be checked with the high-reserve and lower functions in Shannon's ledger. The explicit input list and both compiler passes are included here.

```js
const residual=((()=>{
const rows=[[10,3,0,1],[11,2,0,7],[6,8,0,105],[7,7,0,163],[8,6,0,33],[9,5,0,43],[10,4,0,9],[11,3,0,11],[12,2,0,5],[4,10,1,1201],[7,8,0,35],[8,7,0,225],[9,6,0,11],[10,5,0,57],[11,4,0,3],[12,3,0,9],[13,2,0,7],[5,10,1,1083],[6,10,0,361],[7,9,0,291],[8,8,0,353],[9,7,0,75],[10,6,0,89],[11,5,0,19],[12,4,0,1],[13,3,0,3],[14,2,0,5],[7,10,0,803],[8,9,0,97],[9,8,0,459],[10,7,0,25],[11,6,0,115],[12,5,0,49],[13,4,0,11],[14,3,0,1],[15,2,0,7]];
const D=15,G=14,H=100,PO2=Array.from({length:G+1},(_,i)=>2n**BigInt(i)),PO3=Array.from({length:G+1},(_,i)=>3n**BigInt(i));
function gate(A,B,a,b,h){
 if(a<=A&&b<B&&b>0n)return true;
 if(h===0||a*PO2[h]>A*PO3[h])return false;
 if(a%3n===0n&&b%3n===2n&&gate(A,B,2n*a/3n,(2n*b-1n)/3n,h-1))return true;
 return gate(A,B,2n*a,2n*b,h-1);
}
function v2(x){let h=0;while(x%2n===0n){x/=2n;h++}return h}
const out=[];
for(let [m,v,pass,q0,expectedBad2,expectedLive] of rows){
 let direct=0,join=0,live=0,bad2=0;
 const M=2n**BigInt(m+1),V=2n**BigInt(v),p=3n**BigInt(m),u=3n**BigInt(Math.floor((v-2)/2)+1);
 function weight(A,B,d){
  let full=2**(D+1-d);if(!pass)return full;
  let a=u*p*(A/M)/V,b=u*(p*((B+1n)/M)-1n)/V;
  let h=v2(b+1n),e=v2(a);if(h+2>e)return full/2;
  let q=(b+1n)>>BigInt(h),r=(3n**BigInt(h)*q)%4n;
  return r===3n?0:full;
 }
 function rec(A,B,a,b,d,h){
  if(a<=A&&b<B){direct+=2**(D-d);return}
  if(h>0&&gate(A,B,a,b,G)){join+=2**(D-d);return}
  if(h===H||(a%2n&&d===D)){live+=2**(D-d);bad2+=weight(A,B,d);return}
  if(a%2n){rec(A*2n,B,a*2n,b,d+1,h);rec(A*2n,B+A,a*2n,b+a,d+1,h);return}
  if(b%2n)rec(A,B,3n*a/2n,(3n*b+1n)/2n,d,h+1);
  else rec(A,B,a/2n,b/2n,d,h+1);
 }
 let A=M*2n*V,B=M*BigInt(q0)-1n;rec(A,B,A,B,0,0);
 if(direct+join+live!==2**D||bad2>(pass?2**D:2**(D+1)))throw Error([m,v,bad2,live]);out.push([m,v,pass,q0,bad2,live]);
}

return out;
})());
const roots=((rows)=>{
const H=28,Z=65,P=Array.from({length:Z},(_,i)=>3n**BigInt(i)),Q=P.map((_,i)=>2n**BigInt(i)), PN=P.map(Number);
const INV=P.map(d=>{let a=[];for(let j=0,z=1n;j<Z;j++,z=z*((d+1n)/2n)%d)a.push(z);return a;});
const cache=new Map();
function bank(p,s,b){
 const key=[p,s,b].join(",");if(cache.has(key))return cache.get(key);
 let raw=[];function rec(h,k,B){
  let C=Q[s]*B-Q[h]*b;
  if(C%P[Math.min(p,k)])return;
  if(Q[h]*P[p]<Q[s]*P[k]){
   let d=k-p;if(d<=0){raw.push([0,0]);return}
   let r=(C/P[p])*INV[d][h]%P[d];if(r<0)r+=P[d];
   raw.push([d,Number(r)]);return;
  }
  if(h===H||Q[H]*P[p]>=Q[s]*P[k+H-h])return;
  rec(h+1,k,2n*B);rec(h+1,k+1,2n*B+P[k]);
 }rec(0,0,0n);cache.set(key,raw);return raw;
}
function census(list){
 const seen=P.map(()=>new Set());for(const l of list)for(const [d,r] of l)seen[d].add(r);
 const hist=[];let sum=0n,m=0;for(let d=0;d<Z;d++){const set=seen[d];for(const r of set)for(let i=0;i<d;i++)if(seen[i].has(r%PN[i])){set.delete(r);break}
 if(set.size){sum=sum*P[d-m]+BigInt(set.size);m=d;hist.push([d,set.size]);}}
 return {n:String(sum),m,hist};
}
let base=[[[1,2]],bank(0,0,0n),bank(1,1,1n),bank(2,2,5n)];
let expected=census(base);
if(expected.n!=="185959727"||expected.m!==18)throw Error(JSON.stringify(expected));

let result=[];for(const [m,v,_,q0] of rows){
 let n=Q[m+1]*BigInt(q0)-1n,A=Q[m+v+2],s=0,p=0,b=0n, add=[], sites=[];
 while(s<Z-2 && (A*P[p])%Q[s+1]===0n){
  let z=(P[p]*n+b)/Q[s], odd=z%2n===1n;
  if(odd){b=3n*b+Q[s];p++}s++;
  if(s>2&&b%3n===2n*Q[s]%3n){sites.push([s,p,String(b)]);add.push(bank(p,s,b))}
 }
 const all=census([...base,...add]);result.push({m,v,all,sites});
}
return {H,base:expected,result};
})(residual.map(([m,v,p,q])=>[m,v,p,q]));
const P=3n**18n,N=185959727n;
let dyadic=0n,spill=0n;
for(let i=0;i<residual.length;i++){
 const [m,v,flag,,B]=residual[i];
 const {m:d,n}=roots.result[i].all;
 const A=BigInt(n)*3n**BigInt(18-d),w=1n<<BigInt(34-m-v-17);
 dyadic+=(2n**BigInt(16-flag)-BigInt(B))*(P-N)*w;
 spill+=BigInt(B)*(A-N)*w;
}
if(dyadic!==916120654511180n||spill!==48688499640052n)throw Error("dot products");
console.log(String(dyadic),String(spill));
```

Archive lenses: [the physical onset of disjoint pairs](https://github.com/eliottcassidy2000/math/commit/b66eb408775ab49f6558e8fd25e759adc8978a81) asks where a register first gains new support; [source padding](https://github.com/eliottcassidy2000/math/commit/f222bb745fc93a3a421032c3a88b43aeed984e76) contrasts a broader family with an invariant already paid for; the [ray transport margin](https://github.com/eliottcassidy2000/math/commit/27f7cd0fb92446121999b43221f10744b87ee058) similarly separates a finite residue certificate from its transport to all lifts.

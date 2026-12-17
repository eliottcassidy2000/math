# The actual span-106 witness has exactly fifty smallest prime guard banks

I independently replayed the [thirteen-prime certificate for the optimal actual span-106 witness](https://github.com/eliottcassidy2000/math/blob/15c4218032f321b151275cad5f56ed1b783d4004/research/gilbreath-actual-consecutive-span-106-optimum.md). At the observed start N=392956928868403897, all 13 marked sites and all 94 off-tape composites pass its exact certificates. This note optimizes a different quantity, **the number of distinct prime divisors used to explain all 94 composites at this already fixed start**, and does not search over new CRT start classes.

Exactly **11 primes** are necessary; there are **50** distinct optimal banks when every prime divisor is allowed. The eight primes **2,3,5,7,11,19,23,31** occur in every optimum. The two banks using only primes through 37 share those eight, together with 13 and 37, and choose either 17 or 29. The distribution by the largest prime in the bank is:

| Largest guard | Banks with that largest guard |
|---:|---:|
|37|2|
|43|1|
|53|3|
|61|3|
|83|3|
|283|3|
|683|3|
|8423|3|
|14489|7|
|16349|4|
|321383|4|
|226724843|9|
|789159971|5|

The unrestricted guard-count optimum therefore does not mean every optimal explanation comes from a small wheel. Conversely no cutoff below 37 explains every hole at this start: the smallest prime divisor of the hole at offset 70 is 37.

## Exhaustive reduction without a prime cutoff

A guard prime dividing two distinct off-tape numbers divides their nonzero difference of magnitude at most 106. Thus every shared guard is among the primes at most 106, exactly 21 of which hit at least two holes. For each subset C of these 21 guards, let U(C) be its uncovered holes. Every other prime hits just one hole, so any completion of that specific shared core costs at least |C|+|U(C)| primes. The integer replay finds the minimum of this lower bound to be 11 and exactly 24 cores tied there. Two cores already cover everything with largest guard 37, so the lower bound is sharp independent of whether other tied cores lift.

Among tied cores, only offsets 42,70,84 can remain uncovered. Their complete factorizations are
`
N+42 = 13 * 683 * 8423 * 16349 * 321383
N+70 = 37 * 53 * 61 * 14489 * 226724843
N+84 = 17 * 29 * 43 * 83 * 283 * 789159971.
`
Discard shared guards in these factorizations, since adding one would change the chosen shared core. What remains is exactly the list of possible singleton completions. These may be multiplied independently across uncovered holes, because a singleton guard cannot occur at two of them. Distinct cores or distinct singleton choices give distinct whole banks. The replay certifies the three factorizations by recursive multiplicative-order tests, so this count is not limited to factors below 997 or any other computational cutoff.

This is an exact combinatorial certificate at the observed prime occurrence, not a proof of another occurrence and not a result about the leading Gilbreath column.

```js
const proofData={"F":{"42":["13","683","8423","16349","321383"],"70":["37","53","61","14489","226724843"],"84":["17","29","43","83","283","789159971"]},"cert":{"2":[0,[]],"3":["2",["2"]],"5":["2",["2","2"]],"7":["3",["2","3"]],"11":["2",["2","5"]],"13":["2",["2","2","3"]],"17":["3",["2","2","2","2"]],"23":["5",["2","11"]],"29":["2",["2","2","7"]],"31":["3",["2","3","5"]],"37":["2",["2","2","3","3"]],"41":["6",["2","2","2","5"]],"43":["3",["2","3","7"]],"47":["5",["2","23"]],"53":["2",["2","2","13"]],"59":["2",["2","29"]],"61":["2",["2","2","3","5"]],"67":["2",["2","3","11"]],"83":["2",["2","41"]],"101":["2",["2","2","5","5"]],"181":["2",["2","2","3","3","5"]],"283":["3",["2","3","47"]],"421":["2",["2","2","3","5","7"]],"683":["5",["2","11","31"]],"1811":["6",["2","5","181"]],"1889":["3",["2","2","2","2","2","59"]],"3779":["2",["2","1889"]],"4211":["6",["2","5","421"]],"7559":["13",["2","3779"]],"8423":["5",["2","4211"]],"14489":["3",["2","2","2","1811"]],"16349":["2",["2","2","61","67"]],"321383":["5",["2","37","43","101"]],"2192111":["11",["2","5","29","7559"]],"3909049":["19",["2","2","2","3","11","13","17","67"]],"78915997":["2",["2","2","3","3","2192111"]],"226724843":["2",["2","29","3909049"]],"789159971":["2",["2","5","78915997"]]}};
const N=392956928868403897n,V=[0,4,12,22,40,46,54,60,64,72,90,100,106];
const H=Array.from({length:107},(_,i)=>i).filter(i=>!V.includes(i));
const P=[];for(let p=2;p<=106;p++)if(!P.some(q=>p%q===0))P.push(p);
const bits=H.map((_,i)=>1n<<BigInt(i)), full=(1n<<BigInt(H.length))-1n;
const M=P.map(p=>[p,H.reduce((v,h,j)=>(N+BigInt(h))%BigInt(p)===0n?v|bits[j]:v,0n)])
         .filter(([,v])=>v&&(v&(v-1n))!==0n);
if(M.length!==21)throw Error("shared primes");
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
let least=Infinity,cores=[];
function walk(i,v,C){
 if(i===M.length){const uncovered=full^v,k=C.length+pc(uncovered);
  if(k<least){least=k;cores=[];}if(k===least)cores.push([C,H.filter((_,j)=>uncovered&bits[j])]);return;
 }
 walk(i+1,v,C);walk(i+1,v|M[i][1],[...C,M[i][0]]);
}
walk(0,0n,[]);
if(least!==11||cores.length!==24)throw Error("core count");
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
function pow(a,b,n){let v=1n;for(;b;b>>=1n,a=a*a%n)if(b&1n)v=v*a%n;return v;}
const ok=new Set(["2"]);function cert(s){if(ok.has(s))return;const [raw,fac]=proofData.cert[s];
 const n=BigInt(s),a=BigInt(raw),Q=fac.map(BigInt);
 if(Q.some(q=>q<2n||q>=n)||Q.reduce((a,b)=>a*b,1n)!==n-1n||pow(a,n-1n,n)!==1n)throw Error("Pratt factor "+s);
 for(const q of Q){cert(String(q));if(gcd(pow(a,(n-1n)/q,n)-1n,n)!==1n)throw Error("Pratt order "+s);}
 ok.add(s);
}
const only={};
for(const [z,F] of Object.entries(proofData.F)){
 if(F.map(BigInt).reduce((a,b)=>a*b,1n)!==N+BigInt(z))throw Error("composite factor");
 for(const p of F)cert(p);
 only[z]=F.map(Number).filter(p=>!M.some(([q])=>q===p));
}
const counts=new Map;let intersection=null;
for(const [C,Z] of cores){
 if(intersection===null)intersection=C;else intersection=intersection.filter(p=>C.includes(p));
 function go(i,W){if(i<Z.length){for(const p of only[Z[i]])go(i+1,[...W,p]);return;}
  if(W.length!==11||new Set(W).size!==11)throw Error("guard count");
  const hi=Math.max(...W);counts.set(hi,(counts.get(hi)||0)+1);
 }
 go(0,C);
}
const want=[[37,2],[43,1],[53,3],[61,3],[83,3],[283,3],[683,3],[8423,3],[14489,7],[16349,4],[321383,4],[226724843,9],[789159971,5]];
if(JSON.stringify([...counts].sort((a,b)=>a[0]-b[0]))!==JSON.stringify(want)||String(intersection)!=="2,3,5,7,11,19,23,31")throw Error("profile");

```

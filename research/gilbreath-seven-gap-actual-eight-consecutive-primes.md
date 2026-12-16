# Eight literal consecutive primes extend the cap-18 reflected prefix to seven gaps

The [six-gap witnesses](https://github.com/eliottcassidy2000/math/blob/f54b9272a01d1b0dcca6c133c5250ffcb64aaba1/research/gilbreath-six-gap-actual-consecutive-prime-witnesses.md) extend by one prescribed gap at shift **6**. The following are **eight genuinely consecutive primes**:
```
3389867111547159220797642049
3389867111547159220797642061
3389867111547159220797642077
3389867111547159220797642103
3389867111547159220797642131
3389867111547159220797642143
3389867111547159220797642191
3389867111547159220797642203
```
The gaps are `12,16,26,28,12,48,12`. The intervening integers all have divisors at most **59**, and the eight endpoint primality certificates are exact. This is a bounded, verified example, not a prime-tuples conjecture or a proof of Gilbreath.

At this shift the seven-gap packet needs largest divisor **59** for a shared covering certificate. There are **exactly four** legal CRT classes at this cap, out of 321521084602200000 residue assignments preserving the eight endpoints. Their common modulus including parity is 1922760350154212639070. I sieved these progressions and certified the endpoints by Lucas's criterion using recursive complete factorizations of n−1. The given start is not claimed to be the least start (nor is a sharp-divisor CRT certificate necessary for a consecutive witness).

## Modulo 5 explains why the next try needs a new shift

At shift 3, adding the seventh target adds the missing half-offset residue 1 mod 5. At shift 6, adding the eighth target adds the missing half-offset residue 3 mod 5. The resulting endpoint sets cover every residue mod 5, so neither forbidden extension can consist of primes above 5. The eight-gap list is (e_j=ja+C_j) with (C_j=(0,0,2,9,17,17,35,35,35)). For eight gaps the first possible positive shifts are **12 and 15**. More precisely the complete local condition is (a\equiv0) or (12\pmod{15}): checking p=3 and p=5 gives this intersection, p=7 excludes none of those residues, and larger primes have more classes than the nine endpoints. The computation checks this over one full period mod 105. It is a local admissibility statement, not an occurrence theorem for those shifts.

## Integer-only prime and gap verification

```js
const v=[["3","2",["2"]],["5","2",["2","2"]],["11","2",["2","5"]],["67","2",["2","3","11"]],["37","2",["2","2","3","3"]],["149","2",["2","2","37"]],["1193","3",["2","2","2","149"]],["13","2",["2","2","3"]],["17","3",["2","2","2","2"]],["919","7",["2","3","3","3","17"]],["19","2",["2","3","3"]],["31","3",["2","3","5"]],["41","6",["2","2","2","5"]],["7","3",["2","3"]],["23","5",["2","11"]],["967","5",["2","3","7","23"]],["53","2",["2","2","13"]],["107","2",["2","53"]],["1499","2",["2","7","107"]],["2999","17",["2","1499"]],["329891","2",["2","5","11","2999"]],["4054548427871","13",["2","5","31","41","967","329891"]],["154072840259099","2",["2","19","4054548427871"]],["4622185207772971","2",["2","3","5","154072840259099"]],["220884986709054738149","2",["2","2","13","919","4622185207772971"]],["3389867111547159220797642049","7",["2","2","2","2","2","2","3","67","1193","220884986709054738149"]],["89","3",["2","2","2","11"]],["223","3",["2","3","37"]],["379","2",["2","3","3","3","7"]],["73","5",["2","2","2","3","3"]],["337","10",["2","2","2","2","3","7"]],["229","6",["2","2","3","19"]],["1151","17",["2","5","5","23"]],["55249","11",["2","2","2","2","3","1151"]],["2732836537","10",["2","2","2","3","3","3","229","55249"]],["5647362978325909","6",["2","2","3","7","73","337","2732836537"]],["1072998965881922711","7",["2","5","19","5647362978325909"]],["3389867111547159220797642061","2",["2","2","3","5","7","89","223","379","1072998965881922711"]],["163","2",["2","3","3","3","3"]],["109","6",["2","2","3","3","3"]],["1606879","7",["2","3","3","3","3","7","13","109"]],["547","2",["2","3","7","13"]],["8581337","3",["2","2","2","37","53","547"]],["1029760441","11",["2","2","2","3","5","8581337"]],["43462063587198820718981","2",["2","2","5","7","163","1151","1606879","1029760441"]],["3389867111547159220797642077","2",["2","2","17","31","37","43462063587198820718981"]],["80711121703503790971372431","13",["2","5","89","223","379","1072998965881922711"]],["3389867111547159220797642103","5",["2","3","7","80711121703503790971372431"]],["137","3",["2","2","2","17"]],["131","2",["2","5","13"]],["787","2",["2","3","131"]],["4723","2",["2","3","787"]],["255043","2",["2","3","3","3","4723"]],["101","2",["2","2","5","5"]],["29","2",["2","2","7"]],["59","2",["2","29"]],["3187","2",["2","3","3","3","59"]],["9656611","2",["2","3","5","101","3187"]],["43","3",["2","3","7"]],["1213","2",["2","2","3","101"]],["1489","14",["2","2","2","2","3","31"]],["13047678169","13",["2","2","2","3","7","43","1213","1489"]],["3389867111547159220797642131","10",["2","5","7","11","137","255043","9656611","13047678169"]],["1453","2",["2","2","3","11","11"]],["61027","2",["2","3","7","1453"]],["6689","3",["2","2","2","2","2","11","19"]],["321073","10",["2","2","2","2","3","6689"]],["5779","2",["2","3","3","3","107"]],["523","2",["2","3","3","29"]],["27197","2",["2","2","13","523"]],["4086458039","17",["2","13","5779","27197"]],["275530781810727871","3",["2","3","5","7","321073","4086458039"]],["7714861890700380389","2",["2","2","7","275530781810727871"]],["2777350280652136940041","13",["2","2","2","3","3","5","7714861890700380389"]],["1694933555773579610398821071","19",["2","5","61027","2777350280652136940041"]],["3389867111547159220797642143","5",["2","1694933555773579610398821071"]],["83","2",["2","41"]],["1163","5",["2","7","83"]],["162821","11",["2","2","5","7","1163"]],["151","6",["2","3","5","5"]],["1511","11",["2","5","151"]],["299179","2",["2","3","3","11","1511"]],["71","7",["2","5","7"]],["241","7",["2","2","2","2","3","5"]],["281","3",["2","2","2","5","7"]],["97","5",["2","2","2","2","2","3"]],["6661","6",["2","2","3","3","5","37"]],["2584469","2",["2","2","97","6661"]],["5168939","2",["2","2584469"]],["3479454437108861","11",["2","2","5","7","71","241","281","5168939"]],["2081959398079583850239","11",["2","299179","3479454437108861"]],["3389867111547159220797642191","13",["2","5","162821","2081959398079583850239"]],["67679","19",["2","13","19","137"]],["13553","3",["2","2","2","2","7","11","11"]],["1259","2",["2","17","37"]],["1409","3",["2","2","2","2","2","2","2","11"]],["271","6",["2","3","3","3","5"]],["650401","13",["2","2","2","2","2","3","5","5","271"]],["3710513052200497","5",["2","2","2","2","3","67","1259","1409","650401"]],["25043714531443721248819","3",["2","3","83","13553","3710513052200497"]],["3389867111547159220797642203","2",["2","67679","25043714531443721248819"]]];
const start=3389867111547159220797642049n, offsets=[0,12,28,54,82,94,142,154];
const M=new Map(v.map(([n,w,L])=>[BigInt(n),[BigInt(w),L.map(BigInt)]])), done=new Set([2n]);
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
function pow(a,d,n){let z=1n;while(d){if(d&1n)z=z*a%n;a=a*a%n;d>>=1n;}return z;}
function prove(n){
 if(done.has(n))return;
 const [w,L]=M.get(n);
 if(!L.length||L.some(p=>p<2n||p>=n)||L.reduce((a,b)=>a*b,1n)!==n-1n)throw Error("factorization");
 for(const p of L)prove(p);
 if(pow(w,n-1n,n)!==1n||L.some(p=>gcd(pow(w,(n-1n)/p,n)-1n,n)!==1n))throw Error("Lucas test");
 done.add(n);
}
const sieve=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59].map(BigInt);
for(const z of offsets)prove(start+BigInt(z));
for(let z=1;z<154;z++)if(!offsets.includes(z)&&!sieve.some(p=>(start+BigInt(z))%p===0n))throw Error("uncovered interior");

```

## Residue-count replay
```js

const prime=n=>Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d);
const ps=Array.from({length:250},(_,i)=>i+3).filter(prime);
const pc=x=>{let a=0;while(x){x&=x-1n;a++}return a;};
function count(a,cap,list=false){
 let m=[0];for(const b of [0,2,7,8,0,18,0])m.push(m.at(-1)+(a+b));
 const h=m.at(-1), U=Array.from({length:h-1},(_,i)=>i+1).filter(x=>!m.includes(x)), P=ps.filter(p=>p<=cap),M=(1n<<BigInt(U.length))-1n;
 const options=P.map(p=>Array.from({length:p},(_,i)=>i).filter(r=>!m.some(v=>v%p===r)).map(r=>U.reduce((s,x,i)=>x%p===r?s|1n<<BigInt(i):s,0n)));
 const total=options.reduce((s,L)=>s*BigInt(L.length),1n);
 let node=0;const cache=new Map();
 function rec(R,J){
  if(!R)return J.reduce((s,j)=>s*BigInt(options[j].length),1n);
  if(!J.length)return 0n;
  node++;const k=R.toString(36)+":"+J.join(",");
  if(cache.has(k))return cache.get(k);
  let sum=0,A=[],uni=0n;
  for(let j of J){const C=new Map();let max=0;for(let m of options[j]){const l=m&R;C.set(l,(C.get(l)??0n)+1n);max=Math.max(max,pc(l));uni|=l;}sum+=max;A.push([j,C,max]);}
  if(sum<pc(R)||uni!==R){cache.set(k,0n);return 0n;}
  A.sort((a,b)=>Number(b[2]>1)-Number(a[2]>1)||a[1].size-b[1].size||b[2]-a[2]);
  const [j,C]=A[0], next=J.filter(x=>x!==j);
  let out=0n;for(let [m,t] of C)out+=t*rec(R&~m,next);
  cache.set(k,out);return out;
 }
 
const J=P.map((_,i)=>i),F=rec(M,J); let H=[];
if(list){
const residues=P.map(p=>Array.from({length:p},(_,i)=>i).filter(r=>!m.some(v=>v%p===r)));
function visit(R,J,word){
 if(!J.length){if(!R)H.push(word);return;}
 let j=J[0],next=J.slice(1);
 for(let k=0;k<options[j].length;k++){let r=R&~options[j][k];if(rec(r,next))visit(r,next,word.concat(residues[j][k]));}
}
visit(M,J,[]);
}
return [String(F),String(total),node,H,P];
}
if(count(6,53)[0]!=="0"||count(6,59)[0]!=="4")throw Error("cover count");
const C=[0,0,2,9,17,17,35,35,35];
for(let a=0;a<105;a++){
 const good=[3,5,7].every(p=>new Set(C.map((c,j)=>(j*a+c)%p)).size<p);
 if(good!==(a%15===0||a%15===12))throw Error("shift admissibility");
}
```

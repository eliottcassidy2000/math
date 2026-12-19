# Every three-symbol raw-span tag costs five fresh reads even on actual primes

This upgrades the [three-symbol raw-span obstruction](https://github.com/eliottcassidy2000/math/blob/a6a21c3c796ed7435513d3909435ec0634095d00/research/gilbreath-raw-three-tags-unique-five-read-fiber.md) from wheel templates to consecutive primes and from simultaneous banks to adaptive reads. The independent fault budgets are one ternary comparison error and one wrong fresh second bit; parity and the raw-span tag are accurate. The cap is 14, width seven, with at most two gaps above 8.

**All 22 conflict edges** of the raw-span coloring now have two actual prime windows as witnesses. Each shares parity, can share a received sign log, and has unlike first-hit labels but second-bit distance at most two. If a tag assigns that edge one symbol, the full fresh second-bit plane fails, so the graph must be colored properly even if the task only covers actual primes. The 48 proper three-colorings with the color of 28 fixed all identify spans 40, 44, and 52.

The forcing triple occurs at **44617, 43134029, 83726011**, with half-gap words `2154323, 4354321, 6354323` and distinct first-hit labels **2, never, 1**. All three have the same parity and can give the same noisy sign report. Their fresh lie remains available. For any first binary query, answer a value held by at least two candidates. If two give it truthfully, their remaining one-lie balls need four leaves apiece in the next three queries, while the candidate that already lied needs one more. If all three give it truthfully, they need twelve leaves. Only eight exist. Thus even feedback cannot use four reads. The existing simultaneous five-read construction from the linked work also gives the upper bound.

The replay verifies every prime and every intervening composite by trial division, and checks the sign distances and all colorings. This is a sentence about finite first-hit readout, not about Gilbreath's prime-2 wall.

```js
const edges={"30,42":[["1243212",5045057,-1],["3643212",20725451,1]],"42,46":[["3643212",20725451,1],["5643212",3377557,-1]],"36,48":[["1243215",29597417,6],["3643215",28369031,1]],"44,56":[["1243237",8172467,6],["3643237",30671,1]],"48,52":[["3643323",517571,1],["5643323",14503561,-1]],"42,54":[["1245423",4667567,-1],["3645423",8718833,1]],"32,36":[["1321234",3887549,1],["3321234",2671,-1]],"38,42":[["1321237",4802519,1],["3321237",57602521,6]],"44,48":[["1321276",80669,1],["3321276",61114351,5]],"30,34":[["1323132",229751,1],["3323132",246907,-1]],"36,40":[["1323135",45618101,1],["3323135",43356337,-1]],"50,54":[["1323637",1536581,1],["3323637",38057737,-1]],"38,50":[["1632313",14014499,1],["7632313",32327,2]],"30,38":[["2313213",34902379,-1],["6313213",35345561,1]],"34,42":[["2151323",5387713,2],["6151323",51615107,1]],"36,44":[["2151324",96609193,2],["6151324",5355407,1]],"40,48":[["2153423",198937,2],["6153423",42381839,1]],"42,50":[["2153424",26785537,2],["6153424",101490929,1]],"28,36":[["2313212",19,-1],["6313212",6316601,1]],"46,54":[["2643233",21016393,1],["6643233",5080529,2]],"48,56":[["3236424",37753201,3],["7236424",16966973,1]],"52,56":[["3642346",43079873,1],["5642342",61486939,-1]]};
const triple=[["2154323",44617],["4354321",43134029],["6354323",83726011]];
function measure(w){
 let h=w.slice(), a=[], b=[], hit=-1,mask=0,j=0,d=0;
 while(h.length){
  a.push(h.map(x=>x%2).join(''));
  for(const x of h)mask|=((x>>1)&1)<<j++;
  if(d&&hit<0&&h[0]>1)hit=d;
  const t=h.slice(1).map((x,i)=>x-h[i]);b.push(t.map(x=>Math.sign(x)+1).join(''));h=t.map(Math.abs);d++;
 }
 return [a.join('.')+'/'+b.join('.'),mask,hit];
}

function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
function verify(w,n){const a=[...w].map(Number);if(!prime(n)||a.length!==7||a.some(x=>x<1||x>7)||a.filter(x=>x>4).length>2)throw Error("start");for(const g of a){for(let j=1;j<2*g;j++)if(prime(n+j))throw Error("interloper");n+=2*g;if(!prime(n))throw Error("endpoint");}return measure(a);}
const pop=x=>x.toString(2).replaceAll("0","").length;
const hd=(a,b)=>[...a].filter((x,i)=>x!==b[i]).length;
const span=w=>[...w].reduce((r,x)=>r+2*Number(x),0);
for(const [k,[[w,n],[v,m]]] of Object.entries(edges)){const a=verify(w,n),b=verify(v,m),[p,s]=a[0].split("/"),[q,t]=b[0].split("/");if(p!==q||hd(s,t)>2||pop(a[1]^b[1])>2||a[2]===b[2]||[span(w),span(v)].sort((x,y)=>x-y).join(",")!==k)throw Error("edge");}
const [[P,S],...rest]=triple.map(([w,n])=>{const [a,_,h]=verify(w,n),[p,s]=a.split("/");return [p,s.replaceAll(".",""),h];});
const T=triple.map(([w,n])=>verify(w,n));
if(T.map(x=>x[2]).join(",")!=="2,-1,1"||rest.some(([p])=>p!==P)||[S,...rest.map(x=>x[1])].some(s=>hd(s,"020002201111011201102")>1))throw Error("triple");
const E=Object.keys(edges).map(k=>k.split(",").map(Number)),V=[...new Set(E.flat())].sort((a,b)=>a-b),C={};let count=0;
function go(i){
 if(i===V.length){count++;if(C[40]!==C[44]||C[44]!==C[52])throw Error("colors");return;}
 for(let j=0;j<(i===0?1:3);j++){C[V[i]]=j;if(E.every(([a,b])=>C[a]===undefined||C[b]===undefined||C[a]!==C[b]))go(i+1);}
 delete C[V[i]];
}
go(0);if(E.length!==22||count!==48)throw Error("census");
```

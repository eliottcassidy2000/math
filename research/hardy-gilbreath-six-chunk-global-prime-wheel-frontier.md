# The global six-chunk cap-42 frontier is 19 to 23

The [nine-address minimum](https://github.com/eliottcassidy2000/math/blob/7a6367736b7e789ff859dd5b4933d95af4c22e5e/research/gilbreath-six-chunk-nine-address-selector-global-minimum.md) is six base-64 chunks. Adding every prime test through 19 is still compatible with all nine addresses in one common profile of 32 histograms. Adding 23 reduces the exact global maximum to **seven addresses**. Suffixes can vary, carries are unrestricted, and every odd start below 64^6 is eligible for the census subject to the relevant wheel.

At 19, exactly ten complete profiles cover all nine addresses (143 surviving starts in those profiles). In the usual residue order (449,659,1289,1814,2024,2654,3179,3389,4019), here is one full witness:

    40049567279 57049984559 25376527919 66741192239 67165573679
    39999893039 57345449519 37000515119 53021425199

At 23, for a quota of even eight addresses, 582,179 wheel-valid starts reduce to 266,171 after retaining only endpoint-zero histogram keys that reach the quota. Adding the other endpoint, shift 294, leaves zero. At quota seven, two fully valid profiles remain with 17 starts total. One covers residues (449,1289,1814,2024,2654,3179,3389) via

    40049567279 25376527919 25210947119 67165573679 65876623919
    57345449519 17610788399

This is a global obstruction for the six-chunk **common-profile coverage** requirement, unlike the [fixed-inventory veto at 53](https://github.com/eliottcassidy2000/abstract-structures/blob/e342abb11a2535a8e57becd9a2a63fe59ffa194b/abstract-concepts/gilbreath-cap42-six-chunk-live-carry-full-selector.md) or the [different single-profile veto at 19](https://github.com/eliottcassidy2000/math/blob/b1874f75f2f459c6e23a481f475b0fdfa5c12b49/research/riemann-gilbreath-six-chunk-full-profile-prime-veto.md). It does not rule out individual all-marked prime starts in other profiles.

## Exact replay

Enumerate the nine original mod-4095 classes in their odd congruence lifts. Expand through the 11 and 17 wheel before streaming, then filter by further primes as requested. Group by cumulative histogram keys and discard only groups already missing the quota; later shifts refine the groups. The base-4 digit counts occupy four 5-bit fields and the base-8 counts eight 4-bit fields. All keys are exact Numbers: at n+h≤64^6+293 the counts fit, even in the one possible extra leading digit, and the keys use only 52 bits. Leading partial chunks use the actual integers rather than padding.

~~~js
const H=[0,294,2,150,152,194,200,222,228,270,42,54,68,80,120,144];
const R=[449,659,1289,1814,2024,2654,3179,3389,4019];
const weights=[1,32,1024,32768,...Array.from({length:8},(_,i)=>1048576*16**i)];
const W=Array.from({length:64},(_,x)=>weights[x&3]+weights[x>>2&3]+weights[x>>4&3]+weights[4+(x&7)]+weights[4+(x>>3)]);
const T=Array.from({length:64},(_,x)=>{let v=0;for(let y=x;y;y>>=2)v+=weights[y&3];for(let y=x;y;y>>=3)v+=weights[4+(y&7)];return v});
function key(x){let h=0;while(x>=64){h+=W[x%64];x=Math.floor(x/64)}return h+T[x]}
const max=64**6;
function scan(cap,quota){
 const primes=[11,17,19,23,29,31,37,41].filter(p=>p<=cap),allow=primes.map(p=>Array.from({length:p},(_,i)=>i).map(r=>H.every(h=>(r+h)%p!==0)));
 const P=4095*2*11*17,C0=Array.from({length:P/8190},(_,i)=>i*8190);
 function stream(f){for(let j=0;j<R.length;j++){let r=R[j]+(R[j]%2?0:4095);for(let c of C0){let a=r+c;if(!allow[0][a%11]||!allow[1][a%17])continue;for(let n=a;n<max;n+=P){let ok=true;for(let s=2;s<primes.length;s++)if(!allow[s][n%primes[s]]){ok=false;break}if(ok)f(n,j);}}}}
 function qual(m){let c=0;while(m){c++;m&=m-1}return c>=quota}let G=new Map(),count=0;stream((n,j)=>{let K=key(n);G.set(K,(G.get(K)||0)|(1<<j));count++});
 let B=[];stream((n,j)=>{let k=key(n);if(qual(G.get(k))) B.push([n,j,String(k)])});const stages=[count,B.length];
 for(let h of H.slice(1)){G=new Map();for(let [n,j,k] of B){let v=k+":"+key(n+h);G.set(v,(G.get(v)||0)|(1<<j));}B=B.flatMap(([n,j,k])=>{let v=k+":"+key(n+h);return qual(G.get(v))?[[n,j,v]]:[]});stages.push(B.length);if(!B.length)break;}
 return {cap,stages,profiles:new Set(B.map(x=>x[2])).size,example:B.length?R.map((_,j)=>B.find(v=>v[1]===j&&v[2]===B[0][2])?.[0]??null):[]};
}
const A=scan(19,9), B=scan(23,8), C=scan(23,7);
if(A.profiles!==10 || A.stages.at(-1)!==143 ||
 String(B.stages)!=="582179,266171,0" || C.profiles!==2 || C.stages.at(-1)!==17) throw Error("census");
for(const row of [A,C]){
 const words=row.example.filter(x=>x!==null);
 if(!H.every(h=>[4,8].every(b=>new Set(words.map(n=>(n+h).toString(b).split("").sort().join(""))).size===1))) throw Error("raw histogram");
 for(const p of [2,3,5,7,11,13,17,19,23].filter(p=>p<=row.cap))
   if(words.some(n=>H.some(h=>(n+h)%p===0))) throw Error("wheel witness");
}
console.log(A,B,C);
~~~

This is another distinction between the support of a combinatorial read and realization of actual prime windows. Prime 19 is the last full-coverage cutoff and 23 the first veto in this globally minimized chunk regime, not the corresponding prime thresholds for arbitrary starts.

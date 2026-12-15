# The seven-wheel raises the sharp depth-five span threshold in six charts

The [joint-sign threshold at depth two](https://github.com/eliottcassidy2000/each-problem/commit/9e5029a0c7b105d37d2c3a5142723e0acf38c9a1), the [four-prime wheel](https://github.com/eliottcassidy2000/each-problem/blob/b6dabde77b63723c10a46bacc5182a4167848c2d/gilbreath/four-prime-triangular-slack-wheel-forces-signs.md), and the [wheel and span test for the first sign word](https://github.com/eliottcassidy2000/math/blob/ec53ebebc89cfac90fa08018a1bfeb838e9f60b0/research/gilbreath_wheel_and_span_exact_sign_language.md) retain actual comparisons that the free-sign relaxation cannot see. Here the seven-wheel gives a stronger necessary bound on **the fifth fold itself**, with sharp consecutive-prime realizations in all cases where seven tightens the five-wheel result.

Use seven ordered primes all greater than seven. Their ordered mod-three word is encoded with digits 1,2. Let the six initial heights be the positive half-gaps; subtracting 1 from all six does not change any fold after the first. For a candidate half-gap vector g, let S=sum(g) be its half-span. The offsets of the seven primes from the first are 0 and the partial sums of 2g. If these offsets cover every residue modulo a prime `q` then the vector cannot come from primes all greater than q.

Exactly **six** mod-three words have a larger minimal half-span for a fifth-fold height divisible by three after excluding full coverage mod seven, in addition to mod five. All six lower bounds are attained by actual consecutive primes. In two words the first allowed nonzero multiple of three is forced to be odd, so the first multiple of six needs a further increase. The witness column gives the first prime of a sharp window at the stated half-span; the replay checks consecutivity, not just primality of marked sites.

| mod-three word | using 5 only: mod-three minimum | using 5 and 7: mod-three / mod-six minima | witnesses: first prime for mod-three / mod-six |
|---|---:|---:|---:|
| 1112112 | 17 | 20 / 20 | 72871 / 72871 |
| 1121111 | 18 | 21 / 21 | 106261 / 106261 |
| 1121212 | 11 | 14 / 17 | 1861 / 1459 |
| 1212122 | 11 | 14 / 17 | 1471 / 103 |
| 1221222 | 17 | 20 / 20 | 58189 / 58189 |
| 2222122 | 18 | 21 / 21 | 768347 / 768347 |

For example, 1121212 has smallest positive gap lifts (3,2,1,2,1,2), with half-span 11 and apex zero. Its offsets (0,6,10,12,16,18,22) cover all mod-seven residues but not all mod-five residues. The only smaller candidates than half-span 17 are that vector and its six single +3 increments. Exactly one increment passes the five-wheel, giving (3,2,1,2,1,5) with apex 3, which is not divisible by six. At half-span 17 the consecutive primes (1459,1471,1481,1483,1487,1489,1493) attain apex zero. This is a wheel obstruction on actual heights, not a rule based only on free first-row signs.

## Exact enumeration

The ordered residue word prescribes one of 1,2,3 as the least positive lift at each gap. Enumerate positive lifts through half-span 28, rejecting forbidden intermediate prime residues mod three. In every one of the 124 words that attain the modular target on integer lifts, a joint-wheel modular-zero height occurs at half-span at most 23. The four others can never be zero mod three: they are one unlike residue adjoining six equal residues, so the unique-path boundary argument of the [mod-three signed screen](https://github.com/eliottcassidy2000/each-problem/commit/3d9478e4c6c1ffb2f81b6a6e6ff9a7d9e4471e42) rules them out even with all signs free. Thus the bounded enumeration certifies the exact comparison of minima, not an unsupported absence at larger span.

```js
function make(L,B=38){
 const D=new Map;
 function apex(g){let v=g.slice();while(v.length>1)v=v.slice(1).map((a,i)=>Math.abs(a-v[i]));return v[0];}
 function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
 function ok(g,q){const r=new Set([0]);let z=0;for(const x of g){z+=2*x;r.add(z%q);}return r.size<q;}
 function mk(p,g,s,ir){
  if(g.length===L){
   const v=apex(g), k=p.join("");if(v%3!==0)return;
   const z=D.get(k)??[null,null,null,null,null,null];
   const cand=[s,g.slice(),v];
   if(!z[0]||s<z[0][0])z[0]=cand;
   if(ok(g,5)&&(!z[1]||s<z[1][0]))z[1]=cand;
   if(v===0&&(!z[2]||s<z[2][0]))z[2]=cand;
   if(v===0&&ok(g,5)&&(!z[3]||s<z[3][0]))z[3]=cand;
   if(v%6===0&&(!z[4]||s<z[4][0]))z[4]=cand;
   if(v%6===0&&ok(g,5)&&(!z[5]||s<z[5][0]))z[5]=cand;
   D.set(k,z);return;
  }
  for(let h=1;h<=B-s-(L-g.length-1);h++){const r=(ir+2*h)%3;if(r){p.push(r);g.push(h);mk(p,g,s+h,r);p.pop();g.pop();}}
 }
 for(const p of [1,2])mk([p],[],0,p);
 return [...D].sort((a,b)=>a[0].localeCompare(b[0]));
}
const both = function doBoth(L,B=38){
 const D=new Map;
 function apex(g){let v=g.slice();while(v.length>1)v=v.slice(1).map((a,i)=>Math.abs(a-v[i]));return v[0];}
 function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
 function ok(g,q){const r=new Set([0]);let z=0;for(const x of g){z+=2*x;r.add(z%q);}return r.size<q;}
 function mk(p,g,s,ir){
  if(g.length===L){
   const v=apex(g), k=p.join("");if(v%3!==0)return;
   const z=D.get(k)??[null,null,null,null,null,null];
   const cand=[s,g.slice(),v];
   if(!z[0]||s<z[0][0])z[0]=cand;
   if(ok(g,5)&&ok(g,7)&&(!z[1]||s<z[1][0]))z[1]=cand;
   if(v===0&&(!z[2]||s<z[2][0]))z[2]=cand;
   if(v===0&&ok(g,5)&&ok(g,7)&&(!z[3]||s<z[3][0]))z[3]=cand;
   if(v%6===0&&(!z[4]||s<z[4][0]))z[4]=cand;
   if(v%6===0&&ok(g,5)&&ok(g,7)&&(!z[5]||s<z[5][0]))z[5]=cand;
   D.set(k,z);return;
  }
  for(let h=1;h<=B-s-(L-g.length-1);h++){const r=(ir+2*h)%3;if(r){p.push(r);g.push(h);mk(p,g,s+h,r);p.pop();g.pop();}}
 }
 for(const p of [1,2])mk([p],[],0,p);
 return [...D].sort((a,b)=>a[0].localeCompare(b[0]));
};
const A=new Map(make(6,28)), B=both(6,28);
const C=B.filter(([k,v])=>v[1][0]>A.get(k)[1][0]||v[5][0]>A.get(k)[5][0]);
const want=[["1112112",17,20,20,72871,72871],["1121111",18,21,21,106261,106261],
["1121212",11,14,17,1861,1459],["1212122",11,14,17,1471,103],
["1221222",17,20,20,58189,58189],["2222122",18,21,21,768347,768347]];
if(A.size!==124||B.length!==124||B.some(([,v])=>!v[5]||v[5][0]>23))throw Error("complete minima");
if(JSON.stringify(C.map(([k,v])=>[k,A.get(k)[1][0],v[1][0],v[5][0]]))!==
   JSON.stringify(want.map(v=>v.slice(0,4))))throw Error("six words");
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(const [word,_,h3,h6,p3,p6] of want)for(const [h,p,m] of [[h3,p3,3],[h6,p6,6]]){
 const P=[];for(let x=p;x<=p+2*h;x++)if(prime(x))P.push(x);
 if(P.length!==7||P[0]!==p||P.at(-1)!==p+2*h||P.map(x=>x%3).join("")!==word)throw Error("witness");
 let a=P.slice(1).map((v,i)=>(v-P[i])/2);
 while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 if(a[0]%m)throw Error("height");
}
```

The [cubic wheel audit](https://github.com/eliottcassidy2000/math/commit/61fb8037e90e5b4fa7e7b80223918d567dda2057) distinguishes coefficient residues from actual consecutive-prime realizations. Here seven ordered sites are the first size at which a full mod-seven cover can rule out a gap word. The [integer Hankel span-three units](https://github.com/eliottcassidy2000/math/commit/72801313f86231e7c34233f5a4fd8d87203c0662) retain a span label before quotienting a family; here the half-span is the finite cutoff that rules out unrestricted lifts. The [March waggly metagraph donut census](https://github.com/eliottcassidy2000/math/commit/9155ac5101d36aab20e25db50db16a9e8717fc0c) distinguishes a cut-relative height from global shape; here a sharper local wheel gives neither a cap at growing depths nor a result on the prime-2 wall.

# A shorter lift for the same eight-hole Gilbreath conflict

[Parmenides's eight-hole construction](https://github.com/eliottcassidy2000/abstract-structures/blob/c0f2b4034475354217944ea8b6059799352c0d2e/concepts/local-update-global-read/gilbreath-literal-five-block-eight-hole-conflict.md) asked whether its spread can be reduced while keeping the same tapes and named holes. **Yes: the identical eight-hole conflict fits in start spread 52,435,955,995,592,444,797,648 < 10^23.** The order A,c,A,C,C and all eight within-block addresses are unchanged.

Start from the same short cap-163 placement. Let M=53# and add M times `(0, 440, 716, 1452, 1609)` to the five starts. This preserves their original coordinates only through prime 53; modulo 97 it realizes the required shifts (0,56,22,8,64). Rather than fixing every other prime by CRT, test the now-unlocked primes directly. The 235 marks together with the eight holes fill **only** the 97-wheel, and each of the eight seven-hole subsets passes every prime. All primes beyond 243 are automatic by counting sites.

To find the lift, enumerate or sample increasing representatives of the four required multiplier residues mod 97, precomputing each block's residue masks with the selected holes already attached. Reject a vector as soon as any other prime's five masks cover every class. A bounded positive search yields the displayed witness; no minimum spread is claimed. The result is congruence admissibility, not an assertion that the prime windows occur.

```js
const T=[0,5,0,2,2], X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]], base=[0,2346030053736,2626695451380,4018959046228,5793662827078], K=[0,440,716,1452,1609], mh=[[3,12],[1,282],[1,94],[0,162],[4,200],[3,168],[1,126],[2,162]];
const primes=Array.from({length:242},(_,i)=>2+i).filter(p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true;});
const M=primes.filter(p=>p<=53).reduce((r,p)=>r*BigInt(p),1n);
const S=base.map((s,i)=>BigInt(s)+M*BigInt(K[i]));
const A=T.flatMap((t,i)=>X[t].map(z=>S[i]+BigInt(z))),H=mh.map(([i,z])=>S[i]+BigInt(z));
if(A.length!==235||H.length!==8||new Set([...A,...H]).size!==243)throw Error("size");
if(S.some((s,i)=>i&&s<=S[i-1]+BigInt(X[T[i-1]].at(-1))))throw Error("overlap");
if(String(S.map(s=>Number(s%97n)))!==String([0,56,22,8,64]))throw Error("target");
const bad=Z=>primes.filter(p=>new Set(Z.map(z=>z%BigInt(p))).size===p);
if(String(bad([...A,...H]))!=="97"||H.some((_,i)=>bad([...A,...H.filter((_,j)=>i!==j)]).length))throw Error("conflict");
if(String(S.at(-1))!=="52435955995592444797648")throw Error("spread");
console.log(S.map(String),String(S.at(-1)), H.map(h=>Number(h%97n)));
```

# Five exceptions do not repair either named upper-half band on the mod-30 wheel

In the [ordered midpoint-box model](https://github.com/eliottcassidy2000/math/blob/4079591dae0f78acfc835079dd8bc2a204987288/research/gilbreath-upper-half-edit-cost-on-prime-residues.md), permit each original odd prime to move strictly inside its box only to an integer coprime to the wheel. The boxes preserve order, not primality. On the actual prime prefixes ending at 993,893 and 406,559, for depths 1024 through 2047, **no edit on the mod-30 wheel can leave a monochromatic band with at most five exceptions**, regardless of the number or displacement of the edits. This also applies on the more restrictive mod-210 wheel. For comparison, on the mod-6 wheel three and five exceptions respectively suffice.

## Finite exclusion

Each pair of residue sites 1024 positions apart is locked when neither member has a legal opposite mod-four residue inside its box. Once these pairs are fixed, a target with arbitrary background and prescribed exceptions is attainable iff one of two complementary locked syndromes can be reached. Project each of the 1,024 possible exception pulses to the locked coordinates, retaining the special final boundary pulse. Zero projections can be dropped, and a nonzero projection need be listed only once: two copies cancel. Split any set of at most five distinct projected pulses into a set of at most two and a set of at most three. Hash every XOR of size at most two; compare it against the complement of every XOR of size at most three in each of the two target syndromes. No approximation or probabilistic search is used.

| Endpoint | Wheel | Locked pairs | Distinct nonzero pulses | Exceptions |
|---:|---:|---:|---:|---:|
| 993,893 | 6 | 12 | 70 | exactly 3 |
| 406,559 | 6 | 19 | 96 | exactly 5 |
| 993,893 | 30 | 43 | 226 | at least 6 |
| 406,559 | 30 | 45 | 314 | at least 6 |

## Replay

```js
function solve(){
const L=1000010,z=new Uint8Array(L),p=[];for(let n=2;n<L;n++)if(!z[n]){if(n>2)p.push(n);for(let j=n*n;j<L;j+=n)z[j]=1;}
function query(q,W){const n=p.indexOf(q),P=1024,gcd=(a,b)=>b?gcd(b,a%b):a;const lock=i=>{let j=n-i;for(let x=Math.floor((p[j-1]+p[j])/2)+1;2*x<p[j]+p[j+1];x++)if((x&3)===((p[j]+2)&3)&&gcd(x,W)===1)return false;return true;};const J=[];let target=0n;for(let j=1;j<=P;j++)if(lock(j)&&lock(P+j)){if((p[n-j]^p[n-P-j])&2)target|=1n<<BigInt(J.length);J.push(j%P);}
const D=new Map;for(let u=0;u<P;u++){let x=0n;for(let k=0;k<J.length;k++){const j=J[k];if(u===P-1?j===0:(j&(u+1))===u+1)x|=1n<<BigInt(k);}if(x&&!D.has(x))D.set(x,u+P);}
const A=[...D.keys()], T=[target,target^((1n<<BigInt(J.length))-1n)];
const left=new Map([[0n,[]]]);for(let a=0;a<A.length;a++)left.set(A[a],[a]);for(let a=0;a<A.length;a++)for(let b=a+1;b<A.length;b++){let v=A[a]^A[b];if(!left.has(v))left.set(v,[a,b]);}
let best=Infinity,wit=[];
const check=(x,a)=>{for(const y of T){const b=left.get(x^y);if(b&&a.length+b.length<best){best=a.length+b.length;wit=[...a,...b].map(i=>D.get(A[i]));}}};
check(0n,[]);for(let a=0;a<A.length;a++){check(A[a],[a]);for(let b=a+1;b<A.length;b++){check(A[a]^A[b],[a,b]);for(let c=b+1;c<A.length&&best>4;c++)check(A[a]^A[b]^A[c],[a,b,c]);}}
return [q,W,J.length,A.length,Number.isFinite(best)?best:">5",wit];}
return [6,30].flatMap(W=>[993893,406559].map(q=>query(q,W)));}
const got=solve();
const want=[[993893,6,12,70,3,[1047,1151,1345]],
 [406559,6,19,96,5,[1025,1027,1151,1471,1551]],
 [993893,30,43,226,">5",[]],[406559,30,45,314,">5",[]]];
if(JSON.stringify(got)!==JSON.stringify(want))throw Error(JSON.stringify(got));
```

This distinguishes unrestricted gap-parity edits, residue-site edits, and ordered wheel-eligible edits. It does not establish the sharp threshold above five or prove a statement about integer folds on actual consecutive primes.

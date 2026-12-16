# The length-75 landing-4 tape has an odd-clock veto with no dyadic assumption

Take the exact tape in the [5-and-31 shared parity veto](https://github.com/eliottcassidy2000/math/blob/b0abb134152ce96237c17d9e1d5d8243ecb52f37/research/collatz-length75-candidate-shared-parity-veto-at-5-and-31.md). Even if the dyadic rung, ternary phase and integrality restrictions are all discarded, there is no exponent on the common Pell orbit making its third cleared raw sum a square at both **13 and 881**. Both clocks have period seven up to simultaneous sign.

| prime | cleared square expression | allowed exponent mod 7 |
|---:|---|---|
| 13 | 5v²+9 | {0,4} |
| 881 | 155v²+510 | {1,3,6} |

Here v is the second coordinate of ((1+\sqrt6)(5+2\sqrt6)^e), as in the pinned pair. The two masks are disjoint. This exclusion uses the same affine tape, not an independent choice of Pell seed at each reading. It does not exclude other tapes at depth 75.

The [common exponent separator rule](https://github.com/eliottcassidy2000/math/blob/9eea732e7156c29d07722866a385f3e02186ab9b/research/collatz-common-exponent-shared-digit-tree-and-cycle-tests.md) reduces the two readers to their whole shared seven-clock. Unlike the existing binary witness, this one does not need any initial restriction to turn a possible prime reading into a contradiction. This is a literal joint-witness transfer from the [named overlap in Erdős #600](https://github.com/eliottcassidy2000/math/blob/607feff98ab61e9542f08d4437f2ce682541cedf/research/erdos600-schlafli-exact-two-link-reuse-flow.md).

```js

const w="001110001111110000101101101101101001101100111100111101111110111111010101011";
const D=16n,J=3n**20n,P=14755320499n,K=92064214136n;
let c=-7n,H=1n;
for(const b of w){c*=2n;if(b==='1'){c-=H;H*=3n;}}
const ca=27n*(2n**BigInt(w.length)+H),co=c-7n*H;
if(w.length!==75||H!==3n**48n||ca!==3173725123375401132469083n||co!==-1235123897434251057484380n)throw Error("tape");
const m=(a,p)=>(a%p+p)%p;
function update(u,v,p){return [m(5n*u+12n*v,p),m(2n*u+5n*v,p)];}
const out=[];for(const p of [13n,881n]){
 const sq=new Set(Array.from({length:Number(p)},(_,i)=>m(BigInt(i*i),p)));
 const A=m(8n*J*ca*D*H*P,p),B=m((ca*K+D*co*P)*D*H*P,p);
 let u=1n,v=1n,e=0,mask=[];
 do{if(sq.has(m(A*v*v+B,p)))mask.push(e);[u,v]=update(u,v,p);e++;}
 while(u!==v||(u!==1n&&u!==p-1n));
 out.push({p:Number(p),A:Number(A),B:Number(B),period:e,proj:[...new Set(mask.map(t=>t%7))].sort(),raw:mask.length});
}
if(JSON.stringify(out)!=='[{"p":13,"A":5,"B":9,"period":7,"proj":[0,4],"raw":2},{"p":881,"A":155,"B":510,"period":7,"proj":[1,3,6],"raw":3}]')throw Error(JSON.stringify(out));
```

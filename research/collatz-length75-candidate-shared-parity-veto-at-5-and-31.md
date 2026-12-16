# A shared parity veto at 5 and 31 for a length-75 landing-4 candidate

In the fixed (32,32) shared-seed family, the reverse tape
```
001110001111110000101101101101101001101100111100111101111110111111010101011
```
at landing 4 survives the separate-prime exact phase bank through 10,002 in the early-landing scan. It is **not** a third square join: the prime 5 demands an odd Pell exponent and 31 demands an even one. The argument applies with or without a table seam. This removes one candidate; it is not a full length-75 exclusion.

This uses the [same shared witness as the Gilbreath cone test](https://github.com/eliottcassidy2000/math/blob/3ef597c510837950f2734324bc508786f252a625/research/gilbreath-shared-mod3-mod5-top-cones-through-199999.md), and the [shared-digit separator of the three-clock comparison](https://github.com/eliottcassidy2000/math/blob/9eea732e7156c29d07722866a385f3e02186ab9b/research/collatz-common-exponent-shared-digit-tree-and-cycle-tests.md). The separator here is one bit. In contrast to the [length-67 5-and-97 veto](https://github.com/eliottcassidy2000/math/blob/d1a762132f1696a922355a1e8f7db061e2de3fd1/research/collatz-length67-common-exponent-veto-at-5-and-97.md), no common ternary phase or integrality prime is needed for this particular pair of tests.

## Exact residues

Use the constants and Pell coordinate from the [shared-phase engine](https://github.com/eliottcassidy2000/math/blob/b5dfbe1e93754fa23791bde9b5051b7cd79b505b/research/collatz-third-square-join-exclusion-65-marked-prefix.md). With 48 odd inverses, the tape at landing 4 has rival (aB+16c)/(16H), H=3^48. The third raw sum is (ca B+16co)/(16H), with
```
ca =  3173725123375401132469083
co = -1235123897434251057484380
```
Use B=(8Jv²+K)/P. Multiplying the raw sum by (16HP)² leaves a polynomial in the same square v². Modulo 5 that polynomial is v²+2; modulo 31 it is 11v²+17.

The Pell state is (1+√6)(5+2√6)^e. The v² sequence mod 5 has period 2 up to the joint sign of the state. The square-test mask is {1}. Modulo 31 the corresponding period is 16, and the unrestricted square-test mask is {0,3,6,8,9,10,11,13}. The dyadic rung condition forces e≡5 or 8 mod 16: a direct replay of the common clock mod 2^18 gives e≡23573,64920,89109,130456 mod 131072. Intersecting the 31-mask with {5,8} leaves only 8. The tests thus disagree on parity.

## Standalone replay

```js
const w="001110001111110000101101101101101001101100111100111101111110111111010101011";
const D=16n,J=3n**20n,P=14755320499n,K=92064214136n;
let c=-7n,H=1n;
for(const b of w){c*=2n;if(b==='1'){c-=H;H*=3n;}}
const ca=27n*(2n**BigInt(w.length)+H),co=c-7n*H;
if(w.length!==75||H!==3n**48n||ca!==3173725123375401132469083n||co!==-1235123897434251057484380n)throw Error("tape");
const m=(a,p)=>(a%p+p)%p;
function update(u,v,p){return [m(5n*u+12n*v,p),m(2n*u+5n*v,p)];}
const dv=2n**18n;let u=1n,v=1n,a=[];
for(let e=0;e<131072;e++){if(m(8n*J*v*v+K,2n**21n)===0n)a.push(e);[u,v]=update(u,v,dv);}
if(a.join()!=="23573,64920,89109,130456"||u!==1n||v!==1n)throw Error("dyadic");
let actual=[];
for(const p of [5n,31n]){
 const square=new Set(Array.from({length:Number(p)},(_,i)=>m(BigInt(i*i),p)));
 const A=m(8n*J*ca*D*H*P,p),B=m((ca*K+D*co*P)*D*H*P,p);
 let u=1n,v=1n,e=0,mask=[];
 do{if(square.has(m(A*v*v+B,p)))mask.push(e);[u,v]=update(u,v,p);e++;}
 while(u!==v||(u!==1n&&u!==p-1n));
 actual.push([e,mask]);
}
if(JSON.stringify(actual)!=="[[2,[1]],[16,[0,3,6,8,9,10,11,13]]]")throw Error("prime masks");
const common=a.filter(e=>actual.every(([period,mask])=>mask.includes(e%period)));
if(common.length)throw Error("common exponent");
console.log({a,actual,common});
```

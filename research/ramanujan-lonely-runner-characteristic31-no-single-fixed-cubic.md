# No singleton-plus-one fixed cubic works in characteristic 31

The [common fixed pair (2,5) up through stable base clock 32](https://github.com/eliottcassidy2000/math/blob/b6f5132fef41f37535a65d4ff2c69369eccf72f8/research/lonely-runner-one-fixed-cubic-all-short-base-characteristics.md) cannot extend to all base-64 characteristics by changing the pair. In characteristic 31 at clock 64, **every** fixed cubic has a sign word for which both that cubic and the singleton vanish. One named primitive root already witnesses all 155 failures (the sign word can depend on the offsets). By the [reverse strided transfer](https://github.com/eliottcassidy2000/math/blob/3a25cbbc2a696a04b67c67f4e2fd8eae85a392d1/research/lonely-runner-strided-fixed-bank-exact-transfer.md), the same obstruction holds for a single strided fixed cubic at any larger dyadic clock. This does not rule out one *nonstrided* fixed cubic at a larger clock or one adaptive cubic.

## Certificate

Use the base root α defined by α²=3α+1 over F31. The discriminant 13 is a nonsquare and direct reduction gives α³²=−1, proving primitivity. Represent the first 32 signs by a 32-bit word, bit one meaning +1, with the next 32 obtained by negating. A shift by u has word `(x >>> u) | (~x << (32-u))` for 1≤u≤31. The sign product of three shifts is represented by XOR of their words; with this sign convention the two-input XOR would instead give the negative product. Translating all offsets translates the cubic and multiplies its transform by a unit, so choose one representative of each translate class, written {0,u,v} with minimum numeric support mask. There are 155 since a three-element subset of a group of order 32 has trivial translation stabilizer. Repeated offsets reduce to a shifted singleton.

For (2,5), the explicit sign word is `3380194286`. The rest of the certificates are listed below. Their discovery used a meet-in-the-middle matching of two half-words with opposite remainders, in the style of [Hardy's joint loss count](https://github.com/eliottcassidy2000/math/blob/d28fb44b7447d4c3b5b2cdc16be0dc7907d0aa69/research/hardy-lonely-runner-exact-seventeen-thirty-one-spectral-loss.md). Verification does not rely on that search or on sampling: it checks 155 witness words, evaluating two polynomials over the same quadratic ring for each. The key distinction in the [self-reference versus named arithmetic atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/self-reference-versus-named-arithmetic-clock.md) is that the root and offsets are retained in each receipt. Independent killing marginals do not certify a common zero.

This leaves a concrete next test: find the minimum number of simultaneous fixed cubics at the stable base of characteristic 31; intersect the per-probe bad-word sets at each named factor rather than counting their sizes independently.

```js
const witnesses=[[1,2,3847727936],[1,3,1283137484],[1,4,2378642964],[1,5,3003472296],[1,6,3574207656],[1,7,2978771282],[1,8,2484856964],[1,9,911070934],[1,10,3888875066],[1,11,3410401098],[1,12,3506855916],[1,13,2948696546],[1,14,4015596002],[1,15,2084224340],[1,16,1340947624],[2,3,4055141042],[2,4,3574207656],[2,5,3380194286],[2,6,3438885414],[2,7,3596963946],[2,8,165212834],[2,9,1554299458],[2,10,1075858340],[2,11,2320204084],[2,12,3997215986],[2,13,2998342150],[2,14,1583868378],[2,15,1177081844],[2,16,199423502],[2,17,539979770],[3,4,3603639864],[3,5,2003749978],[3,6,3339425138],[3,7,2030046700],[3,8,1943400140],[3,9,501555528],[3,10,3105038278],[3,11,1093938202],[3,12,4138801330],[3,13,1075014256],[3,14,2896440644],[3,15,1016194314],[3,16,2109283422],[3,17,2319489742],[4,5,2157382642],[4,6,1500290136],[4,7,2030046700],[4,8,114306898],[4,9,1621694042],[4,10,548248956],[4,11,431263174],[4,12,3627697672],[4,13,3958270780],[4,14,32840810],[4,15,178737130],[4,16,3311229274],[4,17,3712514974],[4,18,1464179502],[5,6,2031766090],[5,7,1989027252],[5,8,2063975198],[5,9,418994114],[5,10,1464179502],[5,11,178737130],[5,12,1276185702],[5,13,488034568],[5,14,1861187506],[5,15,2000721760],[5,16,1464179502],[5,17,425092292],[5,18,4245043252],[6,7,1054738202],[6,8,544005814],[6,9,1341684906],[6,10,2161613584],[6,11,3127176630],[6,12,3817475120],[6,13,2260306826],[6,14,4142195108],[6,15,2198266436],[6,16,4271568080],[6,17,905722466],[6,18,2072896228],[6,19,208610446],[7,8,2601205784],[7,9,1397687374],[7,10,4243909662],[7,11,3446794674],[7,12,2280301544],[7,13,919106320],[7,14,1464179502],[7,15,700098882],[7,16,2500673528],[7,17,3237355416],[7,18,1685577358],[7,19,3746886348],[8,9,1663985482],[8,10,286747264],[8,11,190005736],[8,12,28415738],[8,13,2214898092],[8,14,2586241402],[8,15,2328527978],[8,16,3424902720],[8,17,2465447008],[8,18,2498809924],[8,19,4130188408],[8,20,19146350],[9,10,635937110],[9,11,2130951676],[9,12,248375136],[9,13,3041821890],[9,14,1861187506],[9,15,3039497148],[9,16,2221227004],[9,17,1725814450],[9,18,1464179502],[9,19,2645826218],[9,20,3402851230],[10,11,3095159338],[10,12,1728146008],[10,13,2652917842],[10,14,557321210],[10,15,2220746302],[10,16,3047328926],[10,17,2874563656],[10,18,1839568722],[10,19,1633420288],[10,20,28952964],[10,21,4245043252],[11,12,2770292064],[11,13,3748841118],[11,14,3213947374],[11,15,487536026],[11,16,1464179502],[11,17,2584683278],[11,18,1003858064],[11,19,178737130],[11,20,3805102276],[12,13,1881433318],[12,14,3649054972],[12,15,1628414220],[12,16,748053970],[12,17,3805102276],[12,18,2998342150],[12,19,237867632],[13,14,3308184262],[13,15,1137729100],[13,16,3041234274],[13,17,1767953184],[13,18,750110088],[14,15,847576242],[14,16,77852574],[14,17,3028189608],[15,16,208610446]];
const p=31, mod=x=>(x%p+p)%p;
for(let j=0;j<p;j++)if(mod(j*j)===13)throw Error("split");
let a=1,b=0,A=[];
for(let j=0;j<32;j++){A.push([a,b]);[a,b]=[b,mod(a+3*b)]}
if(a!==30||b!==0)throw Error("order");
function zero(x){
 let a=0,b=0;
 for(let j=0;j<32;j++){const s=(x>>>j&1)?1:-1;a+=s*A[j][0];b+=s*A[j][1]}
 return mod(a)===0&&mod(b)===0;
}
const id=T=>T.reduce((s,i)=>s+2**i,0), expected=new Set();
for(let u=1;u<32;u++)for(let v=u+1;v<32;v++){
 const T=[0,u,v],w=id(T);
 if(T.every(i=>id(T.map(j=>(j-i+32)%32))>=w))expected.add(u+","+v);
}
if(expected.size!==155)throw Error("classes");
const rot=(x,u)=>(x>>>u)|(~x<<(32-u));
for(const [u,v,x] of witnesses){
 if(!expected.delete(u+","+v)||!zero(x)||!zero(x^rot(x,u)^rot(x,v)))throw Error([u,v,x]);
}
if(expected.size)throw Error("coverage");
```

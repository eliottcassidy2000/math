# Exact one-tag height spectrum, including the missing leaf counts

The [tagged padding spectrum](https://github.com/eliottcassidy2000/math/blob/21cf7fd88a98ac4e7b59056b585d78b5c12dae8c/research/marked-permutation-tower-exact-height-spectrum-and-extremizers.md) leaves open the same question with no second tag. For the single fixed tag and the [parallel arity-list rule](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md), the exact possible total leaf counts L are:

| Height | Possible leaf counts |
|---|---|
| 0 | every L≥1 |
| 1 | every L≥2 |
| 2 | L=4 and every L≥6 |
| h≥3 | L=2^h and every L≥2^h+3 |

In particular the two apparent padding exceptions for h≥3 are genuine holes, not just limitations of the given construction.

## The small-excess classification

Take any ancestral chain of mergers from round one through round h. All later mergers are binary. If its first merger combines m copies of a type of weight b, the last merger uses m b 2^(h−1) leaves. Thus if L<3·2^(h−1), the chain must start with m=2,b=1. Its later partner at each rank is the unique parked initial type with that many binary levels, because production of any given type from its suffix can occur only once, and initial duplicates would already have merged in round one. Therefore the initial multiset contains exactly the minimum-height spine: two empty types and one parked all-binary type of each length 1,…,h−1.

Write L=2^h+e. If 0≤e<2^(h−1), every extra block must contain some arity other than 2. The only pure binary choices below the excess budget are already occupied by the spine, and another copy would prevent the required initial multiplicity or parked partner. Conversely, any multiset of nonbinary blocks summing to e is allowed: prepending arities never removes a nonbinary entry, so it cannot interact with the spine; its own height is at most floor(log₂ e)<h. The smallest such block has three leaves, which excludes e=1 and e=2 when they are below the threshold. This proves genuine one-tag holes at h≥3 and the e=1 hole at h=2.

At e=2^(h−1) there is one further construction type: a ternary merger of three singleton blocks followed by binary carries. Equality forces this core to use every leaf and requires one copy of each parked type (3),(2,3),…,(2,…,2,3) through list length h−1. Beyond that ternary core, the binary spine with a nonbinary padding multiset still gives all types at this threshold. At h=2 this supplies the exceptional six-leaf height-two tower. For all e≥3 a single parked type (e) suffices to pad the binary minimum, without interacting. A single tree gives height zero and merging L singleton types gives height one.

Thus below the ternary threshold there is also an exact generating function for the number of one-tag extremal-height presentations at each excess: take the coefficient of x^e in ∏_(w≥1)(1−x^w)^(-b(w)), where b(w) is the number of ordered factorizations of w into integers ≥2 with at least one factor not 2. These are multisets of arity lists, not counts of leaf labelings.


## Full count in the entire first dyadic interval

The classification extends from the near-minimum range to **every** 2^h≤L<2^(h+1), for h≥2. Let A(w) count all ordered arity lists of product w, with A(1)=1. Put

    P₂(x)=∏_(w≥1)(1−x^w)^(-A(w)+1_{w is a power of 2}),
    P₃(x)=∏_(w≥2)(1−x^w)^(-A(w)+1_{w=3·2^j for some j≥0}).

Then the exact number is

    [x^(L−2^h)]P₂(x) + [x^(L−3·2^(h−1))]P₃(x),

with negative coefficients interpreted as zero. These two terms have disjoint presentations: the first-round singleton multiplicity is respectively two or three.

Indeed the surviving ancestor first has weight m b, and its final weight m b 2^(h−1)<4·2^(h−1) allows only m b=2 or 3; since m≥2 these both force b=1. In the binary case the unused leaf budget is less than 2^h, so it cannot accommodate any pure binary list beyond the spine. The earlier padding argument applies. In the ternary case the unused budget is less than 2^(h−1). It cannot include another empty list or any parked list (2,...,2,3) of the spine. Conversely *every* padding multiset omitting those types works. No first-round padding output can enter the ternary carry chain: the only way to make (3) is to merge the three original empties, and the only way to make (2,...,2,3) at higher positions is to merge the previous chain type. Induction then separates the padding chain dynamics. Its smaller budget cannot create an independent height h or a collision beyond the terminal spine. This proves the formula without counting labeled leaves.

## Replay

Enumerates all 4356 arity-type multisets through total 18, and checks their exact height spectrum against the table.

```js
function types(n){const a=[];if(n===1)return [ [] ];for(let d=2;d<=n;d++)if(n%d===0)for(const t of types(n/d))a.push([d,...t]);return a;}
function run(a){let h=0;for(;;){const g=new Map;for(const t of a){const k=t.join();g.set(k,(g.get(k)||0)+1);}if([...g.values()].every(m=>m===1))return h;a=[...g].map(([k,m])=>[...(m===1?[]:[m]),...(k?k.split(",").map(Number):[])]);h++;}}
const N=18, T=[];for(let w=1;w<=N;w++)for(const t of types(w))T.push([w,t]);let counts=Array.from({length:N+1},()=>new Map),checks=0;
function f(i,L,a){if(a.length){const h=run(a);counts[L].set(h,(counts[L].get(h)||0)+1);checks++;}
 for(let j=i;j<T.length;j++){const [w,t]=T[j];if(L+w>N)break;f(j,L+w,[...a,t]);}}
f(0,0,[]);
for(let n=1;n<=N;n++)for(let h=0;h<=5;h++){
 const yes=h===0||(h===1&&n>=2)||(h===2&&n>=4&&n!==5)||(h>=3&&(n===2**h||n>=2**h+3));
 if(counts[n].has(h)!==yes)throw Error([n,h]);
}
function pad(n,kind){if(n<0)return 0;const a=Array(n+1).fill(0);a[0]=1;for(const [w,t] of T){if(w>n)break;if(kind===2&&t.every(x=>x===2))continue;
 if(kind===3&&(!t.length||(t.at(-1)===3&&t.slice(0,-1).every(x=>x===2))))continue;
 for(let j=w;j<=n;j++)a[j]+=a[j-w];}return a[n];}
for(let h=2;h<=4;h++)for(let L=2**h;L<=Math.min(N,2**(h+1)-1);L++)if((counts[L].get(h)||0)!==pad(L-2**h,2)+pad(L-3*2**(h-1),3))throw Error([L,h]);
console.log(checks);
```

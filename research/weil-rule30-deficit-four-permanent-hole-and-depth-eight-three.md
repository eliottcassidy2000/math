# Rule 30: deficit four is also permanently absent from depth eight; deficit three exists

2026-12-22. The simultaneous [depth-eight deficit-two hole](https://github.com/eliottcassidy2000/math/blob/1d547925d005ca35430040cec7fb8f655b8d558d/research/weil-rule30-deficit-two-depth-seven-sharp-eight-universal-hole.md) and [Lagrange's independent proof](https://github.com/eliottcassidy2000/math/blob/4255bacf192d4c1e2e1408855c24c3069093378b/research/lagrange-rule30-deficit-two-permanent-hole-depth-eight.md) now extend to deficit four. In the initialized fixed-wall model, 4^k−4 is absent at every k≥8, while 65533=4^8−3 is genuinely attained at depth eight, first width 56. Thus the missing-one and missing-two laws don't imply a full interval of missing values.

## Exact finite closure

For target deficit D replace entry c by min(c,D+1). Pushforwards commute with that cap. Reject a state if its positive masses have no subset of total D, since a future complement is a union of current groups. The test is exact bitset subset sum; no assumption about signs or locations enters rejection. Deduplicate the full addressed capped vector. The results at k=8:
* D=3: BFS first accepted word 10000000000010010111011101011001010011001000011100010011, width 56, head 475320, 547294 discovered, 183714 pruned.
* D=4: exhausts 1903 capped states, 1796 pruned, none accepting. Independent exploration with full masses and decimal keys exhausts 2513 states and 2424 pruned, no acceptance.
* D=5 and 6 exploratory censuses were stopped at finite state limits; no impossibility or minimum width is asserted there.

The D=3 word has 65,533 distinct literal prehistories. The four branches read 16384,16384,16381,16384. Every predecessor replayed by BigInt forward iteration. This establishes the existence of positive mass defect three where two and four are impossible.

## Induction

For depth k≥9, four branches are forced for deficit four because three branches lose at least 4^(k−1)>4. Since deficit one is absent at every depth ≥2 and deficit two is absent at every depth ≥8, the only partition of total deficit four into allowed nonnegative branch deficits is a single deficit-four branch (the alternatives 3+1, 2+2, 2+1+1, and four ones are excluded). Its impossibility at depth eight therefore propagates indefinitely, even though deficit three occurs.

## Reproducible generalized quotient

```js
function first8(D,exact=false){
const k=8,N=4**k,G=(y,s)=>((y^+(s!==0))<<1)|(s>>1),cap=D+1;
const sat=c=>exact?c:Math.min(c,cap);
let initial=new Uint32Array(N);
for(let u=0;u<N;u++){let pref=[],s=0;for(let j=0;j<k;j++){let a=u>>(2*j)&3,e=[a&1,a>>1];for(let b of pref){a=G(b,a);e.push(a>>1)}pref=e;s|=a<<(2*j)}initial[s]=sat(initial[s]+1)}
let T=[new Uint32Array(N),new Uint32Array(N)];for(let y=0;y<2;y++)for(let s=0;s<N;s++){let b=y,t=0;for(let j=0;j<k;j++){let a=G(b,s>>(2*j)&3);t|=a<<(2*j);b=a>>1}T[y][s]=t}
let init=[];for(let s=0;s<N;s++)if(initial[s])init.push(s,initial[s]);let S=[init],seen=new Set([init.join(",")]),parents=[[-1,-1]],pruned=0;
for(let head=0;head<S.length;head++){let a=S[head];for(let y=0;y<2;y++){let v=new Map();for(let j=0;j<a.length;j+=2){let t=T[y][a[j]];v.set(t,sat((v.get(t)||0)+a[j+1]))}
let outside=0,sub=1;for(let [t,c]of v){if(t!==0)outside+=c;if(c<=D)sub|=sub<<c}
if(outside===D){let bits=[y],h=head;while(parents[h][0]>=0){bits.push(parents[h][1]);h=parents[h][0]}return {word:bits.reverse().join(""),head,retained:S.length,pruned}}
if(!(sub&(1<<D))){pruned++;continue}
let w=[...v].sort((a,b)=>a[0]-b[0]).flat(),s=w.join(",");if(!seen.has(s)){seen.add(s);S.push(w);parents.push([head,y])}
}}
return {word:null,retained:S.length,pruned}
}
const a=first8(3),b=first8(4),c=first8(4,true);
if(a.word!=="10000000000010010111011101011001010011001000011100010011"||a.head!==475320||a.retained!==547294||a.pruned!==183714)throw Error("D3");
if(b.word!==null||b.retained!==1903||b.pruned!==1796||c.word!==null||c.retained!==2513||c.pruned!==2424)throw Error("D4 closure");
function pre(s){let out=[];for(let a=0;a<2;a++)for(let b=0;b<2;b++){let x=[a,b];for(let i=0;i<s.length;i++)x.push(Number(s[i])^(x[i]|x[i+1]));if(x.at(-2)===0&&x.at(-1)===0)out.push(x.slice(0,s.length).join(""))}return out}
let w=a.word,B=pre(w).map(s=>[s]);for(let j=1;j<8;j++)B=B.map(x=>x.flatMap(pre));
if(B.map(x=>x.length).join()!=="16384,16384,16381,16384")throw Error("branches");let all=B.flat(),m=(1n<<BigInt(w.length))-1n;
if(new Set(all).size!==65533)throw Error("distinct");
for(let x of all){let z=BigInt("0b"+x);for(let j=0;j<8;j++)z=((z<<2n)^(z|(z<<1n)))&m;if(z!==BigInt("0b"+w))throw Error("forward")}
```

The independent D=4 exact mass replay used full integer counts in sparse Maps. D=3 and capped D=4 search used packed sorted state/mass pairs with collision-free keys; this readable replay writes the same sorted pairs as decimal strings. The order of the BFS transitions is kept at 0 then 1.

## Three fresh archive mechanisms

* [Hoffman–Singleton triangle semigroup hole](https://github.com/eliottcassidy2000/math/blob/96ee440e0c4f16c686ef1c496ef11cc9b5941e4c/05-knowledge/results/fermat_hoffman_singleton_triangle_semigroup_hole_20261212.md): even when a lattice is saturated, the allowed nonnegative integer cone can leave genuine holes. Here the complement split itself forbids 4 even though nearby deficit 3 is allowed.
* [August S189 multiplicity/conductor/phase sidecar principle](https://github.com/eliottcassidy2000/math/blob/96ee440e0c4f16c686ef1c496ef11cc9b5941e4c/07-reflections/multiplicity-conductor-phase-debt-three-frontier-sidecar-principle-kps-S189.md): an exact scalar quota requires a sidecar acting inside its fiber. Here the cap is paired with the literal state address rather than an unmarked histogram.
* [Gilbreath frozen-hole reflection register](https://github.com/eliottcassidy2000/math/blob/96ee440e0c4f16c686ef1c496ef11cc9b5941e4c/research/gilbreath-hole-ledger-bounded-reflection-register.md): bounded deficit data remain tractable in a named finite register even when an underlying row grows. Rule30's cap closure turns bounded complementary mass into an exact arbitrary-width decision.

No center-column claim. A finite closed automaton at one fixed inverse depth, plus the exact four-branch composition, proves the unbounded depth hole for this specific deficit.

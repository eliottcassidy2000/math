# All two-ballot-word 2187/2048 grammars: simultaneous positive-seed gap exclusion and one constant exception

Use ordinary shortcut T(x)=x/2 if even, (3x+1)/2 if odd. For a length-11 word with seven odd steps, T^11(x)=(2187x+B)/2048 on its unique input residue class mod 2048. The ballot-word restriction here is every multiplicative prefix at least one, tested by 3^k≥2^j. There are exactly 30 such words, with distinct B from 2059 to 3767, all B=3 mod4. The 435 unordered pairs have 202 positive differences Δ=B_hi−B_lo, and 126 distinct odd parts δ.

**Result.** For any of these 435 two-word grammars, it is impossible for two distinct positive integer starts in that same grammar to both follow it forever at aligned block boundaries if their initial gap D satisfies
\[
0<D\le 2^{v_2(\Delta)}\,2048^{11}.
\]
In particular one common bound for *all* pairs is 2^123, since every Δ is divisible by four. This is an exclusion on pair separations at arbitrary absolute heights, not a proof of the single-seed conjecture. Except for one constant-distance case, the normalized integer gap fails by the fourteenth block transition. The exceptional difference Δ=556 for the words 11011111000 and 11111010100, with D=4, is impossible for infinite positive starts by the repeated-single-word argument below.

## Difference state and all-height monotonicity

Order the two starts x<y, D=y−x. Both selected words give
\[
2048D'=2187D+\epsilon\Delta,\quad \epsilon\in\{-1,0,1\}.
\]
Here the same word gives 0, and different words give the signed offset difference. Since Δ≤1708<2187, positivity of the order is preserved at every existing transition. An infinite aligned pair necessarily has D_t divisible by 2^v where v=v2(Δ) (reduce its next difference equation modulo 2^v). Therefore every normalized d_t=D_t/2^v in an infinite pair is a positive integer governed by
\[
2048d'=2187d+\epsilon\delta,\quad\delta=\Delta/2^v\text{ odd}.
\]
This distinction matters for finite records: a final physical step could lose the required divisibility before termination at the next gate. The finite counts below concern the normalized (next-gate-closed) difference.

The three allowed residues are distinct because 0<δ≤427<1024. Also 2048(d'−d)=139d+εδ. If this is negative, its magnitude is smaller than δ<2048, impossible for an integer difference. Thus d'≥d. Equality only when δ=139d, ε=−1; at that d the next residue choice is uniquely the same, so the difference remains constant and the upper and lower seeds must use the low and high B word, respectively, at *every* step. Only δ=139 occurs as a positive multiple of 139 in the ballot gap bank (417 does not). Its only pair has Δ=556. Repetition of one word on a positive seed forever is impossible: exact iteration gives 2048^j dividing (139 x+B) for every j (multiply the affine formula by 139), since 2187 is odd. Hence 139x+B=0, contradicting positivity. This disposes of the constant exception at every height.

## Universal signed-digit prefix wheel and cheap reuse

Set a=2187,b=2048. Build all normalized sign strings of length K=11 first for δ=1. At depth j maintain r∈[0,b^j), u with x=r+b^j z and d_j=u+a^j z. A chosen ε gives next radix digit
\[
c=-(au+\epsilon)(a^{j+1})^{-1}\pmod b,\quad
r'=r+b^jc,\quad u'=(a(u+a^jc)+\epsilon)/b.
\]
The three new digits are distinct, so exactly 3^K residues. Store r and u, not the expanded word. For an arbitrary odd δ the prefix residue is δr mod b^K. Indeed, scaling the affine recurrence by δ multiplies all prefix equations, and multiplication by δ is bijective modulo b^K. Take the unique representative d in (0,b^K], including b^K for residue 0. Its endpoint after K steps is
\[
d_K=\delta u + a^K(d-\delta r)/b^K.
\]
Thus each gap bank uses the same 177147 universal leaves, with no re-enumeration of word trees. It is now deterministic to iterate from d_K until no residue permits an integer successor. Exact positive endpoint handling is essential for the zero leaf.

Replay: all 126 odd gaps × 177147 leaves = 22,320,522 normalized gap records, with only 265,720 shared cylinder nodes. Exactly one constant record (δ,d)=(139,1), handled above. All other records fail: 22,287,681 complete exactly 11 transitions; 32,793 exactly 12; 47 exactly 13. No nonconstant normalized survivor completes 14; the smaller independent depth-nine direct replay gives 2,480,058 records, 11 maximal nonconstant depth-eleven survivors. Consequently no infinite pair in the asserted physical gap range can exist. The code first checks all pair offsets, counts actual exact normalized survivors, and keeps the constant case separate.

Archive: [9/8 aligned ratio exclusions](https://github.com/eliottcassidy2000/math/commit/42eecd2baf59f5f2b03fa7d8c7abe3ce61093272), [three-spacing carry equations](https://github.com/eliottcassidy2000/math/commit/5cb35ac5a5bb6a49f982d2d3ed377b5d42da73c4), [physical first-retreat signs](https://github.com/eliottcassidy2000/math/commit/9194841208abbf3b4674d583521a347d5aadba36). The [Plasma corpus](https://github.com/plasma-ai/collatz/tree/356812b5f350b4c518d42897b2b8d17495ff7754) motivates the shared-start and same-multiplier methods; we make no claim that its 9/8 wall gives the present 2187/2048 grammar for every counterexample. Larger (nonballot) B-gap banks can have Δ≥a, so positivity, coalescence, and distinct digits must be revisited rather than inherited.

### Replay

```javascript

let W=[];for(let mask=0;mask<2048;mask++){let k=0,b=0,ok=true,w="";for(let j=0;j<11;j++){let bit=(mask>>j)&1;w+=bit;if(bit){k++;b=3*b+(1<<j)}if(3**k<2**(j+1))ok=false}if(k===7&&ok)W.push({w,b})}let G=new Map;for(let i=0;i<W.length;i++)for(let j=i+1;j<W.length;j++){let x=Math.abs(W[i].b-W[j].b),v=x;while(v%2===0)v/=2;if(!G.has(v))G.set(v,[]);G.get(v).push([W[i].w,W[j].w,x])}
let a=2187n,B=2048n,K=11;function inv(a,m){let [x,y,u,v]=[a,m,1n,0n];while(y){let f=x/y;[x,y]=[y,x%y];[u,v]=[v,u-f*v]}if(x!==1n)throw Error('not unit');return (u%m+m)%m}
let mod=1n,c=1n,states=[[0n,0n]],visits=1;for(let j=0;j<K;j++){let z=inv(a*c%B,B),next=[];for(let [r,u] of states)for(let e of [-1n,0n,1n]){let d=((-(a*u+e)*z)%B+B)%B;let num=a*(u+c*d)+e;if(num%B)throw Error('inverse');next.push([r+mod*d,num/B])}states=next;mod*=B;c*=a;visits+=states.length}
let fixed=[],max=0,leaders=[],dead=0,records=0,hist={},long=0;for(let [odd,L] of G){let p=BigInt(odd);let residues=new Set([0n,((p*inv(a,B))%B+B)%B,((-p*inv(a,B))%B+B)%B]);for(let [r,u] of states){let start=(r*p)%mod;if(start===0n)start=mod;let d=p*u+c*((start-p*r)/mod);let steps=K;records++;if(d<start)throw Error('monotonic');if(d===start){if(p!==139n*start)throw Error('not fixed');fixed.push({odd,start:String(start),pairs:L});continue}
while(true){let z=(a*d)%B,e=z===0n?0n:z===p?-p:z===B-p?p:undefined;if(e===undefined)break;let next=(a*d+e)/B;if(next<=d)throw Error('unexpected fixed');d=next;steps++;if(steps>500)throw Error('long')}
dead++;hist[steps]=(hist[steps]||0)+1;if(steps>max){max=steps;leaders=[]}if(steps===max)leaders.push([odd,String(start)])}}
console.log({K,mod:String(mod),total:records,visits,distinctOdd:G.size,fixed,dead,hist,max,leaders})

```

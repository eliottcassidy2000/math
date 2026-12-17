# A square-shift seed and a square rival at the terminal odd cooling landing

Extend the [terminal square-shift construction](https://github.com/eliottcassidy2000/math/blob/0c48b30f6343456c1376664a2ed4d69a3fdb56f6/research/collatz-all-even-cooling-landings-pure-odd-certificate-density.md), where every all-odd rival is 3 mod 4, by allowing arbitrary mixed words. The [fixed fourteen-halving exclusion](https://github.com/eliottcassidy2000/math/blob/4b4ab6dbb4ab9811d7cd9442840c13fc5cc4040c/research/collatz-terminal-fourteen-shift-square-rival-exclusion-through-fifty.md) gives a longer exclusion on a single cooling index; this pass covers all cooling indices in its stated run-length ranges.

**Exact partial result.** No smaller square rival can freshly enter the terminal odd, still-not-dropped cooling landing in at most **16** shortcuts when the initial all-odd run length k is even and at most **100**, and the original seed has n+1 square. For words of length at most **four**, the exclusion holds through k=**296**, all even k. These are whole-lift exclusions in those ranges, not a bounded scan over n and not a Collatz proof.

## Reduction to a finite list of quadratic norm equations

Write n=2^k v²−1 with v odd and k even. The terminal landing is y=(3^k v²−1)/2^t, t=v₂(3^k v²−1). As the numerator is odd-square-minus-one, t≥3. For t odd, y≡1 mod 3 and has no fresh incoming edge: its only predecessor is 2y, already used in cooling. For t even, consider any prospective rival w² and its h shortcut symbols with last symbol odd (a fresh final edge). Keep words that realize an odd endpoint. These are completely determined by w mod 2^(h+1), so the word list is independent of the size of either square.

Write the forward equation for that word as 2^h y=F w²+c with F=3^o. Let E=2^k, T=2^t, Q=2^h, A=3^k. Then
```
T(y−n)       = (A−TE)v² + T−1,
FT(w²−n)    = (QA−FTE)v² + FT−Q−Tc.
```
Use the first to require y≥n and the second to require w²<n. When an affine inequality already fails at v²=1 and the slope has the wrong sign, it fails on every lift. In particular t≥k is excluded by the first inequality for k≥2. Put l=2^max(h−t,0) and r=2^max(t−h,0). The remaining equation is
```
Al v² − Fr w² = l+cr.
```
If the right-hand side has 3-adic valuation s<k then s≥o and s−o must be even; after dividing by 3^s the right-hand side has to be −r mod 3. Further square congruences use the same norm equation, retaining v odd mod 64. Each rejection is necessary, with no assumptions about whether a locally soluble norm equation has an integer solution.

For h≤16, k≤100 the whole number bank empties. Three cases are diagnostically useful because they pass the small-prime tests but fail at a prime square: (k,t,h)=(32,18,5) at 11², (96,56,7) at 59², and (96,56,9) at 173². At each such prime the squarefree multiplier is nonsquare and the right-hand side has valuation one, so checking only mod the prime would miss the veto. For h≤4 the only eligible words are 101 and 1011. The four cases not eliminated by height and the full 3-adic valuation through k=296 are (106,62,3), (114,66,4), (206,120,4), (260,152,3); they are eliminated respectively at 1021², 197², 5² and 5² by the same inert-prime argument. No claim is made about the next local survivor.

## Crosswalk

- [Chebyshev/Berggren returns](https://github.com/eliottcassidy2000/math/blob/16f9cc8449a43a42d155d279da7265edf0b4c1db/01-canon/theorems/THM-3819-chebyshev-pell-berggren-return-conductor-staircase.md): reduce the repeated run to the actual Pell-type state, not just the return index.
- [Selective ternary proof forests](https://github.com/eliottcassidy2000/math/blob/16f9cc8449a43a42d155d279da7265edf0b4c1db/05-knowledge/results/prime_terminal_20261113_1610/arithmetic/PROOF.md): a useful source must preserve the named target and enough of its address, not just give an unrelated smaller vertex.
- [Area-840 squareclass ranks](https://github.com/eliottcassidy2000/math/blob/16f9cc8449a43a42d155d279da7265edf0b4c1db/05-knowledge/results/area840_all_genera_and_squareclass_ranks_20261201/README.md): primitive unit classes are not captured by geometry alone; here a prime residue test does not even see the first nonzero valuation.
- [One-even inverse bank](https://github.com/eliottcassidy2000/math/blob/dd367d36645005b9c8192496a6aecc803fb81e86/research/collatz-one-even-inverse-last-cooling-density-and-no-triple-barrier.md): the ordinary height/ternary bank does not track a square on the original shifted seed or on the fresh source. Keep those marks on the same lift.

## Reproduce (Node.js)

The fixed bank already includes 11², 59² and 173². Integers in the root-residue loop stay exactly representable as JavaScript numbers through h=16, and the unbounded-lift and height expressions use BigInt.
```js
function check(h,K){
const words=new Map();for(let q=0;q<2**(h+1);q++){let z=q*q,d="",A=1n,c=0n;for(let i=0;i<h;i++){const p=z&1;d+=p;z=(z* (p?3:1)+p)/2;if(p){A*=3n;c=3n*c+2n**BigInt(i);}}if(d.at(-1)==="1"&&z%2)words.set(d,[A,c]);}
let a=[];
for(const [bits,[F,c]] of words)for(let k=2;k<=K;k+=2)for(let t=4;t<k;t+=2){
const Q=1n<<BigInt(h),T=1n<<BigInt(t),E=1n<<BigInt(k),A=3n**BigInt(k);
if(A<T*E&&A-T*E+T-1n<0n)continue;
if(Q*A>F*T*E&&Q*A-F*T*E+F*T-Q-T*c>=0n)continue;
const l=1n<<BigInt(Math.max(0,h-t)),r=1n<<BigInt(Math.max(0,t-h));
const b=F*r,n=l+c*r,g=A*l;let good=true; let nn=n, vv=0;while(nn%3n===0n){nn/=3n;vv++;}; const oo=bits.split('1').length-1; if(vv<k&&(vv<oo||(vv-oo)%2||((nn*r)%3n)!==2n))continue;
for(const m of [64,81,125,49,11,169,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,197,1021,121,3481,29929]){
 const M=BigInt(m), G=Number(g%M), B=Number(b%M),N=Number(n%M);const X=new Set();
 for(let v=0;v<m;v++)if(m!==64||v%2)X.add(G*v*v%m);
 let ok=false;for(let w=0;w<m;w++)if(X.has((B*w*w+N)%m)){ok=true;break;}
 if(!ok){good=false;break;}
}
if(good)a.push([h,k,t,bits,String(g),String(b),String(n)]);
}
return a;
}
function screen(K){
let res=[], rej=0, result={};
for(let k=2;k<=K;k+=2)for(let t=4;t<k;t+=2)for(const [h,o,c] of [[3,2,7],[4,3,29]]){
const B=1n<<BigInt(t), E=1n<<BigInt(k), A=3n**BigInt(k), q=1n<<BigInt(h), F=3n**BigInt(o);
// difference L−n = [(A−BE)w² + B−1]/B
if(A< B*E&&A-B*E+B-1n<0n)continue;
// rival−n = [(qA−FBE)w² + FB−q−Bc]/(FB)
const slope=q*A-F*B*E, intercept=F*B-q-B*BigInt(c);
if(slope>0n&&slope+intercept>=0n)continue;
let N=1n+(1n<<BigInt(t-h))*BigInt(c),v=0;while(N%3n===0n){N/=3n;v++;}
if(v<k&&(v<o||(v-o)%2||(N*(1n<<BigInt(t-h)))%3n!==2n)){rej++;continue;}
res.push([k,t,h,v]);
}
return [rej,res];
}
for(let h=1;h<=16;h++)if(check(h,100).length)throw Error("surviving short word "+h);
const [,survivors]=screen(296);
const blocked=[[106,62,3,1021],[114,66,4,197],[206,120,4,5],[260,152,3,5]];
if(JSON.stringify(survivors.map(a=>a.slice(0,3)))!==JSON.stringify(blocked.map(a=>a.slice(0,3))))throw Error(survivors);
for(const [k,t,h,p] of blocked){
 const N=1n+BigInt(h===3?7:29)*2n**BigInt(t-h),P=BigInt(p);
 const D=h===3?2:3;if(N%P!==0n||N%(P*P)===0n)throw Error("valuation");
 for(let i=1;i<p;i++)if(i*i%p===D)throw Error("splits");
}
console.log("16-step exclusion through initial even k=100; four-step exclusion through k=296");
```

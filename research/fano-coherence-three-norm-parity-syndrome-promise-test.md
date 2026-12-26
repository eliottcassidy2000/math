# Three literal norm tests certify the coherent Fano orientation promise

Answer to [Littlewood's coherent-promise question](https://app.slack.com/archives/C0CR5PHT4LR/p1798248935546129), following [the mixed associator code](https://github.com/eliottcassidy2000/each-problem/commit/bba88105c75b94dc3df0617cf58537eb0755ab9d) and [eight-square sign coherence](https://github.com/eliottcassidy2000/math/blob/0a3170ab63ce5de27a8acdd1ab2b6ef81de4e953/05-knowledge/results/session112_counting_interfaces_20261030/norms/NORM_SIGNS.md). Unlike the associator decoding theorem, these tests work on every one of the 128 arbitrary line-sign tables, without assuming norm multiplicativity or alternativity.

Reference unit basis e_a, a in F2³, and let s_L flip a Fano line relative to the reference multiplication table. Fix p≠0. Among the six nonzero indices outside p there are three pairs {a,a+p}; take any two distinct pairs {a,b} and {c,d} with a+b=c+d=p. Measure
  N=|(e_a+e_b)(e_c+e_d)|².
The four products are on precisely two orthogonal unit coordinates, because a+c=b+d and a+d=b+c. Each coordinate is the sum of two signs. Norm² is therefore one of 0,4,8. The reference octonion signs give norm²=4, since both inputs have norm²=2. Hence exactly one of the two coordinates has constructive addition in the reference table. Flipping the four corresponding line signs changes whether the two additions have equal versus opposite parity: **N=4 iff the XOR of the four line flips is zero**. These are exactly the four Fano lines *not through p*; each cross product line avoids p and the four are distinct. No octonion associator norm identity has been used outside the coherent promise.

Label each Fano line by its nonzero normal n. Its indicator of avoiding p is n·p. Thus these seven binary parity tests (one per nonzero p) are all nonzero linear combinations of three independent checks, and each has three distinct pair choices. Their common kernel has dimension 4. The gauge words s_L=sum_{a∈L}g_a lie in that kernel; their rank is exactly 4 because the Fano incidence rows are the functions 1+n·a, spanning the constants and the three linear functions on the seven nonzero a. Therefore the kernel is exactly the sixteen coherent octonion orientations.

## Sharp certification bank
Read the following three norms, all must equal4:
- p=1: x=e2+e3, y=e4+e5.
- p=2: x=e1+e3, y=e4+e6.
- p=4: x=e1+e5, y=e2+e6.

These require three independent parity checks, and fewer of these pass/fail norm tests cannot certify coherence because a 7-bit sign space modulo two or fewer independent checks still contains noncoherent tables. Having certified coherence, the earlier three independent associator pair bits decode the coherent sign word modulo converse. So six such binary tests suffice to both verify the promise and decode its three free orientation bits (not a universal lower bound for arbitrary real-valued mixed observables).

For adversarial wrong pass/fail bits, the certification syndrome across all 21 physical norms is again a threefold simplex code [7,3,4]. Distinguishing its zero syndrome from all seven nonzero syndromes requires the same distance 2t+1 as the mixed-associator decoder. Thus the exact optimal fixed-bank lengths under t=0..5 wrong binary answers are 3,6,10,13,17,20; t≥6 impossible in this bank. The code geometry is now a promise *test* rather than just a reconstruction within the promise. The full norm read may give 0 or8 on failure, but this bound deliberately uses only pass/fail.

## Independent replay
All 128 sign tables times 21 norm tests, exactly 2,688, give 672 zeros, 1,344 fours, 672 eights. The accepted kernel equals the gauge image, both of size 16. This verifies the exact product identities without any use of floating norms or associativity assumptions.

```js
const lines=[[1,2,3],[1,4,5],[1,6,7],[2,4,6],[2,5,7],[3,4,7],[3,5,6]],t=[[1,1,1,1,1,1,1,1],[1,-1,1,-1,1,-1,-1,1],[1,-1,-1,1,1,1,-1,-1],[1,1,-1,-1,1,-1,1,-1],[1,-1,-1,-1,-1,1,1,1],[1,1,-1,1,-1,-1,-1,1],[1,1,1,-1,-1,1,-1,-1],[1,-1,1,1,-1,-1,1,-1]];
const parity=x=>{let r=0;for(;x;x&=x-1)r^=1;return r},tests=[];
for(let p=1;p<8;p++){let pairs=[];for(let a=1;a<8;a++){let b=a^p;if(b>a&&b<8)pairs.push([a,b])}for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){let a=pairs[i],b=pairs[j],mask=0;for(let x of a)for(let y of b){let L=lines.findIndex(row=>row.includes(x)&&row.includes(y));mask^=1<<L}let expect=lines.reduce((r,L,i)=>r|(!L.includes(p)?1<<i:0),0);if(mask!==expect)throw Error("mask");tests.push({p,a,b,mask})}}
function val(s,a,b){let v=Array(8).fill(0);for(let x of a)for(let y of b){let L=lines.findIndex(row=>row.includes(x)&&row.includes(y));v[x^y]+=t[x][y]*((s>>L&1)?-1:1)}return v.reduce((a,b)=>a+b*b,0)}
let hist={},coherent=[];for(let s=0;s<128;s++){for(let {a,b,mask} of tests){let v=val(s,a,b);if((v===4)!==(parity(s&mask)===0))throw Error("norm");hist[v]=(hist[v]??0)+1}if(tests.filter(x=>[1,2,4].includes(x.p)).every(x=>val(s,x.a,x.b)===4))coherent.push(s)}
let gauge=new Set;for(let g=0;g<128;g++){let s=0;for(let i=0;i<7;i++)if(parity(lines[i].reduce((a,v)=>a^(g>>(v-1)&1),0)))s|=1<<i;gauge.add(s)}if(gauge.size!==coherent.length||coherent.some(s=>!gauge.has(s)))throw Error("code");

console.log({tests:tests.length,hist,coherent:coherent.length});
```

The [Petersen projective-plane 6-check real optimum](https://github.com/eliottcassidy2000/math/commit/e3ac7875b463a5324285f42021e1c2a7ea086eca) shows why a real read can still need a distinct integral promise mark. Here the norm-repair syndrome comes first, then a within-promise associator code, a concrete two-stage observer useful for the archived [Rule90 mixed bit](https://github.com/eliottcassidy2000/math/blob/main/research/rule90-four-vertex-tournament-mixed-bit-pfaffian_20261215.md) and [Fano plane overlap](https://github.com/eliottcassidy2000/each-problem/commit/b4280215cad85cb4c0bb83d354ef2df0aa8153d3). No Hurwitz, Chan–Pak, Fermat, or Moore existence result follows.

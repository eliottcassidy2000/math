# Optimal radius-two apex observer with exact span

[Fermat's prime witnesses](https://github.com/eliottcassidy2000/math/blob/a1b72b5e719ab531e639ef21fc9b1084c4e2b3ab/research/fermat-gilbreath-actual-prime-eleven-gap-optimal-prism-bank.md) and [Hardy's free-span extension](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/research/hardy-gilbreath-eleven-gap-free-span-exact-17-bank.md) establish 17 reads at eleven gaps. Shannon and Riemann extend the construction. Here is a strictly shorter physical radius, with a uniform proof for ALL L≥3 (not just 6k−1): **ceil(3L/2) interval reads, all of length one or two**. The exact span is trusted, at most one interval answer is wrong, and all named physical reads are separate even after contracting endpoints.

Start with all 2L−1 length-one and length-two intervals. If L is odd remove length-one edges (i,i+1) for even i=2,4,...,L−3. If L is even remove those for even i=2,4,...,L−4 plus the last length-two edge (L−2,L). Count is ceil(3L/2).

Proof: contract prefix sites 0,L. Let x_i be a binary nontrivial quotient cut, x_L=x_0, and d_i=x_i XOR x_(i+1). The d word has positive even weight. Length-one reads see d_i; length-two reads see transitions d_i XOR d_(i+1). Omitted length-one positions are isolated and avoid the first two and last two positions.

Odd L: at least three transitions suffice. Zero transitions would be all ones, impossible by parity. One transition means an even-length initial or final run of ones, with at least two selected ones. Two transitions need one selected one: otherwise positive even weight on isolated interior omitted positions forces at least four transitions.

Even L: zero transitions means all ones and at least three selected positions. If the last transition (between d_(L−2) and d_(L−1)) does not occur, the same one/two-transition arguments apply. If it occurs, t≥4 full transitions suffice. t=1 forces one terminal one or L−1 initial ones, both impossible. t=2 gives either an initial run plus the last one, or a run ending at the penultimate position. Both have at least two selected ones (the second run contains L−3,L−2). t=3 requires one selected one, again by the four-transition obstruction for even weight supported on isolated omitted positions. Every nontrivial cut thus has size ≥3.

Three edge-disjoint quotient paths from the anchor to each site recover heights by the median of signed path sums, using the trusted span to correct the endpoint identification. At most one path in each triple is contaminated. Recover all gaps and the apex. In the unrestricted model Fermat's open-chamber cut perturbation works unchanged because both endpoints lie on the same shore; every singleton quotient cut needs ≥3 reads. Lower bound ceil(3L/2). Radius one cannot attain even a single interior degree three, so radius two is sharp.

Actual-prime necessity at L=5,11 uses Fermat's interior singleton cut witnesses and the joint endpoint witness. The new five-gap endpoint witness (independently also found by Shannon and Riemann) consists of primes
2789,2791,2797,2801,2803,2819
and
4493,4507,4513,4517,4519,4523.
Same span 30, ordered residues mod12 agree, apices 5 and 3. The eleven-gap endpoint pair is Hardy's 7719401 and 39341177, span 156, apices 7 and 1. All and only edges incident to the fused endpoint differ. Thus 8 and 17 respectively are exact on actual primes, with radius two. General actual-prime necessity remains open.

## Replay
```js
const prime=p=>{if(p<2)return false;for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true};
const apex=t=>{while(t.length>1)t=t.slice(1).map((v,i)=>Math.abs(v-t[i]));return t[0]};
for(const [starts,t,apices] of [
 [[2789,4493],[[1,3,2,1,8],[7,3,2,1,2]],[5,3]],
 [[7719401,39341177],[[3,6,4,8,4,3,8,7,5,7,23],[15,6,4,8,4,3,8,7,5,7,11]],[7,1]]
]){
 const L=t[0].length;
 const P=t.map((g,i)=>{const a=[starts[i]];for(const v of g)a.push(a.at(-1)+2*v);
 for(let k=a[0];k<=a.at(-1);k++)if(prime(k)!==a.includes(k))throw Error("adjacency");return a});
 if(P[0].some((x,i)=>x%12!==P[1][i]%12)||t.some((x,i)=>apex(x)!==apices[i]))throw Error("marks");
 for(let u=0;u<=L;u++)for(let v=u+1;v<=L;v++)
 if((P[0][v]-P[0][u]!==P[1][v]-P[1][u])!==((u===0||u===L)!==(v===0||v===L)))throw Error("cut");
}
for(let L=3;L<=17;L++){
 const E=[];
 for(let i=0;i<L;i++){
 if(!(i>=2&&i%2===0&&i<=L-(L%2?3:4)))E.push([i,i+1]);
 if(i+2<=L&&!(L%2===0&&i===L-2))E.push([i,i+2]);
 }
 if(E.length!==Math.ceil(3*L/2))throw Error("budget");
 for(let m=1;m<1<<(L-1);m++)
 if(E.filter(([u,v])=>((m>>(u%L))^(m>>(v%L)))&1).length<3)throw Error("cut");
}
```

## Historical bridges
- [March S43 free-cycle bridge theorem](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/01-canon/theorems/THM-106-free-cycle-bridge.md): nonuniform orientation against a triangle forces a named bridge. Here nonuniform binary cuts force transition reads, and even run parity bounds their number.
- [March S315 prism codec](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/04-computation/prism_codec_s315.py): the score profile is side information before residual recursion; free span is such a score with an exact effect on the cut space.
- [August THM-3501 Rule 30 universal-cover Green potential and slack holonomy](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/01-canon/theorems/THM-3501-rule30-universal-cover-green-potential-and-slack-holonomy-seam.md): universal endpoint and cyclic arcs differ by marked holonomy. Here trusted span literally fixes endpoint holonomy, so the quotient cut derivative closes with even parity. This is an exact local readout result, not a leading-wall or Rule 30 proof.

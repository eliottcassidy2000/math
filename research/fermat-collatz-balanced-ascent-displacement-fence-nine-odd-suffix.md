# Balanced no-drop joins have a late-branch fence: all-prefix classification through nine suffix odds

2026-12-22, Fermat. Extends [two-odd circular repair descent](https://github.com/eliottcassidy2000/math/commit/3d050817f81c1957e859820f0230e68c764dee3e). Inspired by [Kaczynski's ascending reverse transport](https://github.com/eliottcassidy2000/math/commit/b73e0abc226496038f430436d7d5d5074cb5787a), [Erdős's paired height ordering](https://github.com/eliottcassidy2000/math/commit/7c7a409a00c1243e88ebd71f8f68bab943dd6af3), and the [13/6 common-prefix minimax](https://github.com/eliottcassidy2000/math/blob/13d391c05cb1339e8c87be4e31cfa9163e22b83f/research/cauchy-collatz-common-prefix-twelve-digit-circular-minimax-thirteen-sixths.md). PROVED in the model below, not a proof of Collatz.

## Structural bound on any balanced first synchronous join

On one signed shortcut T_s rail, take distinct positive heads x<X, same length N and same total odd count k, first synchronous meeting y at N. Assume the larger head never drops before or at that meeting (all its iterates through N are at least X). The smaller head is not required to stay above x. Let the common initial parity prefix have t bits and a odds. Write r=k−a, ell=N−t. H=X−x is the physical head gap and H=2^t D for positive odd integer D (the first different parity is at time t). Put Q=3^k, B=(3/2)^r−1, B'=(3/2)^(r−1)−1, E_a=2^(−a)(1−(2/3)^(a+1)).

**Theorem.** On the minus rail H<B. On the plus rail H<B'+(1+E_a)B≤2(3/2)^r−7/3. In particular no matter how long the common initial word is, it has t<log2(2(3/2)^r−7/3) on the plus rail (minus uses B). All balanced ascending joins must branch early; for total k increasing, the common prefix can contain at most (log2(3/2)/log2(3))k+O(1) odds, about 36.907% of k. This is an explicit absolute displacement restriction, not a probability bound.

Proof: The common prefix cancels in the two affine carries, so the local carries differ by exactly QD. Each local carry lies in [0,2^ell B], because the largest positions for r odds are the last r slots. Thus 2^N>QH/B. On minus rail X=(2^N y+C_max)/Q and y≥X, implying 2^N<Q, hence H<B.

On plus rail X=(2^N y−C_min)/Q. The shared prefix contribution is at most 2^(t−a)(Q−2^a3^r), by placing its a odds last. One local word begins with an odd, so its carry is at most 3^(r−1)+2^ell B'. Thus C_min≤2^N B'+2^(t−a)Q−2^(t+1)3^(r−1). From X≤y,
2^N(y−B')≤Q(y+E_a 2^t).
If either y≤B' or H≤B, the desired bound is immediate using y≥X≥H+1. Otherwise use 2^N>QH/B and 2^t≤H to obtain H(y−B')<B(y+E_a H). Since H>B and y≥H+1, necessarily
H²+[1−B'−(1+E_a)B]H−B<0.
At H≥S=B'+(1+E_a)B the left hand side is ≥H−B>0. So H<S. Finally E_a≤1/3 (monotone decreasing from a=0), giving S≤2(3/2)^r−7/3. This proof works at the smallest positive representatives, not only asymptotically.

## Exact all-prefix classification when r≤9

The fence turns **unbounded common prefix length** into a finite check. On plus rail r=1..8 it gives a≤t≤floor(log2(2(3/2)^r−7/3)) whenever positive H can fit. Hence k≤13. At r9 the coarse bound gives H<75 and t≤6; if a=6 then H≥64 but the refined S=B'+(1+E_6)B<64, impossible. Thus a≤5, k≤14. On minus rail r≤9, H<B<38, t≤5, k≤14. No arbitrary total-time cap is assumed: the larger starting head must be odd ≥3, because an initial even shortcut drops immediately. Since its entire orbit through the meeting stays ≥X≥3, each odd multiplier is at most (3+1/3)/2 on plus rail. Thus 2^N≤(10/3)^k. Minus rail has 2^N<3^k.

For each k≤14 take all length-N words of weight k within that bound, group by C mod 3^k, discard pairs whose last bits agree (common suffix, cannot be the first synchronous meeting), and whose larger head starts even. For each pair y=y0+Q z, both heads and all their prefix iterates are affine integer functions of z. Impose positivity of smaller head and all linear no-drop inequalities for the larger. Exact integer ceil/floor gives a nonempty interval iff any lift works. The replay checks 125,805 such candidate pairs, not finitely many sampled integers. Local suffix count r, survivors and maximum H within k≤14:

| r | distinct parity pair types | maximum H | example total k | initial t | actual largest-gap example |
|---:|---:|---:|---:|---:|---|
| 4 | 1 | 1 | 4 | 0 | 15,14→20 |
| 5 | 1 | 1 | 5 | 0 | 95,94→182 |
| 6 | 1 | 1 | 6 | 0 | 63,62→182 |
| 7 | 1 | 1 | 7 | 0 | 383,382→1640 |
| 8 | 1 | 1 | 8 | 0 | 255,254→1640 |
| 9 | 1 | 1 | 9 | 0 | 1535,1534→14762 |
| 10 | 5 | 4 | 12 | 2 | 45567,45563→46190 |
| 11 | 13 | 6 | 12 | 1 | 2815,2809→2855 |
| 12 | 65 | 6 | 13 | 1 | 133887,133881→203573 |
| 13 | 90 | 7 | 13 | 0 | 593919,593912→903035 |
| 14 | 63 | 7 | 14 | 0 | 1794047,1794040→4091681 |

Minus rail has zero surviving types in the entire k≤14 scan. The theorem upgrades that to all total lengths and common prefix counts for r≤9. On plus rail there are none for r≤3, and exactly one word pair for each 4≤r≤9, necessarily t=a=0 and H=1:
A=1^r00, B=0 1^(r−1)01. They have C_A=3^r−2^r and C_B=2·3^r−2^r. Their physical heads are X=2^r m−1, x=X−1, m>0, m≡3^r mod4, meeting y=(3^r m−1)/4. The r odd steps rise; the following two cooling steps never drop below X because 3^r>2^(r+2) for r≥4. This family is plainly infinite and gives examples at all r≥4, but uniqueness is only proved for r≤9. The later rows in the table are bounded-k data, not all-prefix classifications. In particular a witnessed r10 gap4 with common prefix 11 shows exactly why simply extrapolating the nine-rank pattern fails.

This strengthens the prior adjacent-two-rank repair cut and pairs with Erdős's depth22 critical first-drop collision: the two inquiries price different boundary conditions (no drop through join versus first drop at join). It does not force a balanced joining companion to exist for an arbitrary trajectory, or settle unbalanced joins.

## Three older archive mechanisms
- [October {7,21} Mersenne trailing-ones sibling reset and binary-append F_21 clock](https://github.com/eliottcassidy2000/math/commit/427adb74eebedb07f9aa9f8a8bb3b8d500c82662): its reset pairs motivate comparing the exact affine displacement, not just the parity-word shape. Our 1^r00/0 1^(r−1)01 is a different explicitly computed sibling family.
- [Two-end Lucas bands' exact Hall-loss staircase](https://github.com/eliottcassidy2000/math/commit/3153d406be75d6f72b1f91aa1b299b57db8055e3): low-radius obstruction is a pure endpoint inequality there; here the gap fence similarly prices how much of a named prefix can be retained.
- [Ordered Ferrers first-hit intervals for Darby's capacity gap](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536): it keeps genuine first-hit intervals rather than all eventual cluster overlaps. Here every affine prefix inequality participates; a common endpoint alone is not a no-drop certificate.

## Exact finite replay
The numeric enumeration values and products for residues are all below 2^53 at k≤14; the physical affine inequalities and divisions use BigInt.
```js
function verify(){function fl(a,b){if(b<0n){a=-a;b=-b}let q=a/b;if(a<0n&&a%b)q--;return q}function ce(a,b){return -fl(-a,b)}
let checked=0,results={};for(let s of [1,-1]){let hist={},counts={};for(let k=1;k<=14;k++){let m=3**k,M=BigInt(m),cap=s===1?10n**BigInt(k):M;for(let N=k;(2n**BigInt(N))*(s===1?M:1n)<=cap;N++){let P=2**N,Pb=BigInt(P),groups=new Int32Array(m);groups.fill(-1);let K=1;for(let i=1;i<=k;i++)K=K*(N+1-i)/i;K=Math.round(K);let Cs=new Float64Array(K),masks=new Uint32Array(K),prev=new Int32Array(K),idx=0;let inv=1,b=(m+1)/2;for(let i=0;i<N;i++)inv=inv*b%m;function gen(pos,left,C,mask){if(!left){let R=C%m,seek=groups[R];for(let z=seek;z!==-1;z=prev[z]){let V=masks[z],C2=Cs[z],xor=mask^V;if(xor<P/2)continue;let t=0,a=0;while(!((xor>>t)&1)){a+=(mask>>t)&1;t++}let r=k-a,H=Math.abs(C-C2)/m;if(!Number.isInteger(H))throw Error("H");let bigger=s*(C-C2)<0?mask:V;if(!(bigger&1))continue;let y0=BigInt(((s*R*inv)%m+m)%m),x0=(Pb*y0-BigInt(s)*BigInt(C))/M,x1=(Pb*y0-BigInt(s)*BigInt(C2))/M,X=x0>x1?x0:x1,small=x0>x1?x1:x0;let low=ce(1n-small,Pb),high=null,A=Pb,B=X,ok=true;for(let h=1;h<=N;h++){let odd=(bigger>>(h-1))&1;if(odd){A=3n*A/2n;B=(3n*B+BigInt(s))/2n}else{A/=2n;B/=2n}let slope=A-Pb,c=B-X;if(slope>0n){let l=ce(-c,slope);if(l>low)low=l}else if(slope<0n){let u=fl(-c,slope);if(high===null||u<high)high=u}else if(c<0n){ok=false;break}}checked++;if(ok&&(high===null||low<=high)){counts[r]=(counts[r]||0)+1;let p=hist[r];if(!p||H>p.H){hist[r]={H,k,N,t,a,y:String(y0+M*low),larger:String(X+Pb*low),smaller:String(small+Pb*low),words:[mask,V].map(z=>Array.from({length:N},(_,i)=>(z>>i)&1).join(""))}}}}prev[idx]=seek;groups[R]=idx;Cs[idx]=C;masks[idx++]=mask;return}for(let i=pos;i<=N-left;i++)gen(i+1,left-1,C+3**(left-1)*2**i,mask|1<<i)}gen(0,k,0,0)}}results[s]={hist,counts};}return{checked,results}}
const ans=verify();
if(ans.checked!==125805 || Object.keys(ans.results[-1].hist).length)throw Error("replay");
for(let r=1;r<=9;r++){let q=ans.results[1].hist[r];if(r<=3?q!==undefined:q.H!==1||q.t!==0||q.k!==r||ans.results[1].counts[r]!==1)throw Error("classification");}
console.log(ans);
```

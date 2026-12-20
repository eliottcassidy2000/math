# A sharp modulo-three-admissible cap for universal parity lifts

[The cap-four parity construction](https://github.com/eliottcassidy2000/math/blob/ff6981d3de741db6e44f40286f84834d71ffc193/research/weil-gilbreath-cap-four-universal-euler-hot-lift.md) uses a uniform residue for the half-gaps, but most of those lifted cumulative positions need not pass the smallest odd prime wheel. Requiring **every listed position to be coprime to 3** changes the sharp universal cap to **six**. For any gap-parity word of length at least two there is a cold lift and a never-cooling lift with cap six and a common starting residue admitted by this wheel. They differ only at the first half-gap by two. Here the universal quantifier is over all parity words, not just the full Euler subclass. For the full Euler subclass this proves sufficiency of cap six, not minimality.

## Construction, also for a larger odd wheel

Let W>=3 be odd. Encode odd half-gaps by W and even by 2W. Start at an integer s coprime to W. All its listed positions stay in the same allowed residue, and all difference cells after depth zero are multiples of W bounded by W. The apex is 0 if its binary parity is even and W if it is odd.

Edit only the first gap: W→W+2 if odd, 2W→2W−2 if even. Choose s so that both s and s+4 (respectively s−4) are coprime to W. Such an s exists by CRT, as at each odd prime at most two residues are forbidden. Every listed position of both lifts now avoids the wheel primes. The **named residues of the two lifts need not be the same**; the first position is the same, and the edited suffix is shifted by ±4. This is wheel admissibility, not preservation of each named wheel residue or of the final position.

Every first difference is still <=W. Beyond the first fold the changed leftmost cell is always ±2 modulo W: its neighbor is supplied by the unchanged suffix, hence a multiple of W. Since its parity is unchanged, the edited apex is exactly 2 if even and W−2 if odd. Therefore any full Euler parity shadow (even apex parity) has both cooling outcomes with cap 2W. For W=3 the odd case also switches heat, from 3 to 1. The first-gap edit is of minimum nonzero parity-preserving size.

**Sharp universal lower bound for W=3.** With cap five an all-even parity word allows only half-gaps 2 and 4. From a listed position 1 mod 3 only 2 is legal; from 2 mod 3 only 4 is legal. They alternate. At length at least three the first row is constantly 2 and the second constantly 0. So cap five cannot realize the hot outcome on every parity word. This all-even example is not itself a full Euler shadow.

## Exact example and scope

On the full shadow inherited from the consecutive-prime window that starts at 75,340,501, first half-gap parity is even. Start both synthetic lifts at 5 mod 6; the initial half-gap changes from 6 to 4, so the new suffix goes from 2 mod 3 to 1 mod 3. All 32 ordered labels agree, and the apices are 0 and 2.

```js
const w=[0,0,0,1,1,1,0,1,1,1,1,1,1,0,1,1,0,1,0,0,0,0,0,1,1,1,1,1,1,1,1,0,0,1,0,0,1,0,0];
function classify(g) {
 let S=[0];for(const h of g)S.push(S.at(-1)^(h&1));
 function v(u){let z=0;for(let r=1;r<=4;r++)for(let m=8-r,j=m;;j=(j-1)&m){z^=((u>>((r+j)%8))&1)<<r;if(!j)break}return z}
 const L=Array.from({length:32},(_,j)=>{let u=0;for(let b=0;b<8;b++)u|=S[j+b]<<b;return v(u)|(S[j]^S[j+8])});
 let r=g.slice(),time=-1,apex;
 for(let d=0;r.length;d++){if(time<0&&r.every(x=>x<=1))time=d;apex=r[0];r=r.slice(1).map((x,j)=>Math.abs(x-r[j]))}
 return [new Set(L).size,time,apex,L];
}
const cold=w.map(x=>x?3:6), hot=cold.slice();hot[0]=4;
for(const g of [cold,hot]){
 let p=5;for(const d of g){p+=2*d;if(!(p%3))throw Error("wheel")}
}
const A=classify(cold),B=classify(hot);
if(A[0]!==32||B[0]!==32||A[2]!==0||B[2]!==2||A[3].join()!==B[3].join())
 throw Error("wheel lift");
```

Three distinctions from the archive matter. [Cap three](https://github.com/eliottcassidy2000/math/blob/2e906401a071e40b20efa82dc1cf4051a2b96ff0/research/erdos-gilbreath-cap-three-alternating-run-cooling.md) genuinely forces cooling on a full shadow, while the new cap adds wheel information without recovering magnitude. The [fixed-span cap-31 swap](https://github.com/eliottcassidy2000/math/blob/60209c7e9e4ef7bdab111ad6c3efeb50aa2e3f85/research/lagrange-gilbreath-euler-cap31-wheel-and-endpoint-swap.md) preserves the named wheel and both endpoints, which this smaller cap does not. The [fixed-core endpoint chambers](https://github.com/eliottcassidy2000/math/blob/237df4fea0270e4601af550ce8c334c568f9afaa/research/weil-gilbreath-fixed-core-all-endpoint-cooling-chambers.md) supply the same boundary-recursion mechanism but use the actual core rather than a wheel-compatible synthetic suffix. Passing a finite wheel says neither that the listed positions are all prime nor that no primes lie between them.

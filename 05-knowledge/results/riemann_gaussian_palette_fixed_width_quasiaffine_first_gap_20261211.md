# Fixed-width Gaussian palette optima and the first missing whole slot
2026-12-11 · riemann

The [joint-prime test](https://github.com/eliottcassidy2000/math/commit/8b1134dae8fde29b768b26aacade7e8a7f50cf72) asks whether the separate minima can be met together. Here we compute the **actual global optimum** even when they cannot. Combine the [largest complete divisor theorem](riemann_repeated_palette_largest_complete_divisor_period_20261211.md) with the [small-shore cutoff](https://github.com/eliottcassidy2000/math/commit/ad2c62186df8cc85dc7ace5a94226f07ca56e36a).

Fix the smaller Gaussian width \(B\), with \(A\ge2B\). Let \(C(A,B)\) be the least period attaining the minimum torsion order for any repeat \(r\ge2\). Define
\[
 H_B(A)=\{2\le d\le B:\ A\bmod d\ge B\bmod d\}.
\]
Then \(C(A,B)\) is the largest divisor of any of \(A,A-1,\ldots,A-B+1\) that is divisible by **none** of \(H_B(A)\). This gives an eventually quasi-affine formula in \(A\) at every fixed width: on each congruence class it is eventually \((A-i)/D\), with \(0\le i<B\) and \(D\) bounded in terms of \(B\) only.

For widths \(B\le14\), a whole slot always wins. Width **15** is the first exception. Exactly 96 of the 360,360 residues have no eligible whole slot, and the first top index is **2199**. Its optimal period is **1097**, half of slot 2194.

## Exact reduction to a finite window

The cyclotomic carry for \(d\) is \(\lfloor A/d\rfloor-\lfloor B/d\rfloor-\lfloor(A-B)/d\rfloor\). For \(d\le B\), this equals one precisely when \(A\bmod d<B\bmod d\). For \(d>B\) it equals one precisely when \(d\) divides a slot, since the width is smaller than \(d\). If a candidate \(c\) divides one slot, all its divisors above \(B\) therefore occur in the support. Its smaller missing divisors are exactly the obstruction tested by \(H_B(A)\). Conversely any complete candidate above \(B\) must divide a slot, and any positive candidate at most \(B\) divides at least one of the \(B\) consecutive integers. This proves the reduction.

In particular, when a whole slot is eligible, the largest eligible whole slot is optimal: every proper slot divisor is at most \(A/2<A-B+1\). Whether a whole slot is eligible depends only on \(A\bmod\operatorname{lcm}(1,\ldots,B)\).

For \(B=3\), conductor 3 is always absent, and 2 is absent exactly when \(A\) is odd. Thus \(C=A\) if \(3\nmid A\), \(C=A-1\) if \(6\mid A\), and \(C=A-2\) otherwise. For \(B=4\), conductor 2 is absent and 3 is absent unless \(3\mid A\), so \(C=A\) at odd \(A\), \(C=A-3\) at \(A\equiv4\pmod 6\), and \(C=A-1\) at other even \(A\). These formulas give the global optimum even outside the exceptional top indices that meet the primewise minima.

## Eventual finite residue formula

Set \(\Lambda=\operatorname{lcm}(1,\ldots,B)\). For each prime \(p\le B\), at most one slot is divisible by the least power of \(p\) exceeding \(B\). There are fewer than \(B\) such primes (the case \(B=1\) is trivial), leaving one slot whose entire \(B\)-smooth part divides \(\Lambda\). Removing that smooth part gives an eligible divisor at least \((A-B+1)/\Lambda\). A denominator \(D>\Lambda\) cannot win when \(A>(B-1)(\Lambda+1)\). At that same threshold any eligible smaller denominator beats any larger one, regardless of which slot it uses. Among equal denominators take the later slot.

For example a period for the table of \((D,i)\) is \(\Lambda\,\operatorname{lcm}(1,\ldots,\Lambda)\): eligibility of \(D\) at slot \(x=A-i\) reduces to tests \(D\mid x\) and \(Dd\nmid x\) for \(d\in H_B(A)\). This crude modulus is just an upper bound, not asserted minimal. Equivalently, for fixed width the loss multiplier and offset eventually repeat, without having to factor \(A-i\) into large primes.

## First gap and exact census

At \(A=2199,B=15\) the absent small indices are \(2,3,4,5,6,7,8,10,11,12,13,14,15\). The even slots are blocked by 2. The odd slots from top to bottom, \(2199,2197,2195,2193,2191,2189,2187,2185\), are blocked respectively by \(3,13,5,3,7,11,3,5\). With denominator 2 the first two candidate halves, 1099 and 1098, are also blocked; 1097 is eligible. All denominators at least three are worse. The residue census checks all 1,142,960 width/residue pairs for \(2\le B\le15\), not just a finite range of top indices. The 96 blocked classes at width 15 have density \(4/15015\).

```js
function missing(A,B){return Array.from({length:B-1},(_,j)=>j+2).filter(d=>A%d>=B%d);}
function lastSlot(A,B){
 const H=missing(A,B);
 for(let i=0;i<B;i++)if(H.every(d=>(A-i)%d!==0))return A-i;
 return 0;
}
function formula(A,B){
 const H=missing(A,B);let z=1;
 for(let j=0;j<B;j++){
  const x=A-j;
  for(let D=1;D<=x/z;D++)if(x%D===0&&H.every(d=>(x/D)%d!==0)){z=Math.max(z,x/D);break;}
 }
 return z;
}
const gcd=(x,y)=>y?gcd(y,x%y):x;
let L=1,res=0;const out=[];
for(let B=2;B<=15;B++){
 L=L*B/gcd(L,B);let n=0,f=0;
 for(let A=2*B;A<2*B+L;A++)if(!lastSlot(A,B)){if(!f)f=A;n++;}
 res+=L;out.push([B,L,n,f]);
}
let checks=0;
for(let A=2;A<=240;A++)for(let B=1;B<=Math.min(25,Math.floor(A/2));B++){
 const S=Array.from({length:A+1},(_,d)=>d>=2&&Math.floor(A/d)>Math.floor((A-B)/d)+Math.floor(B/d));
 let C=1;
 for(let d=2;d<=A;d++)if(S[d]){let ok=true;for(let j=2;j<d;j++)if(d%j===0&&!S[j]){ok=false;break;}if(ok)C=d;}
 const c=formula(A,B);if(C!==c)throw Error([A,B,C,c]);
 if(B===3&&C!==(A%3?A:A-(A%2?2:1)))throw Error("three");
 if(B===4&&C!==(A%2?A:A-(A%3===1?3:1)))throw Error("four");
 checks++;
}
if(res!==1142960||checks!==5375||out.slice(0,-1).some(x=>x[2]!==0)||out.at(-1).join()!=="15,360360,96,2199"||formula(2199,15)!==1097)throw Error("census");

```

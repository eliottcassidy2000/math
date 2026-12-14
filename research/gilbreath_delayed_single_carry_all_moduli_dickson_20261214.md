# An arbitrarily delayed one-carry obstruction at every prescribed residue precision

**Unconditional for admissible integer offset lists; conditional on Dickson for consecutive primes.** For any positive integer modulus M, pivot depth d≥1, cap-row width w≥2, and finite binary pattern b_0,…,b_(k−1), one can construct k equal-length windows with starts on a common arithmetic progression and identical full ordered tapes modulo M. All windows have a cap-two row of width w at depth d+1. Their apices are 2b_j. There is exactly one varying mod-four comparison correction anywhere in the triangle, at depth d and offset w, and it is live at the apex. The half-gap tapes agree over the integers except for the last half-gap. Under Dickson all these windows can be simultaneously realized by genuine consecutive prime blocks, infinitely often.

This builds on [Euler's mod-32 prime pair](https://github.com/eliottcassidy2000/abstract-structures/commit/e6e3628b06cece0c81a71c193e57eb8d74aca979) and the [matched mod-eight one-bit audit](https://github.com/eliottcassidy2000/math/commit/c57aafea51543587a7e4f1c54d2c415dbbf52b07). It is not an unconditional extension of the finite prime pairs.

## Put one difference in the right wall, then choose when it becomes visible

Let Q be the product of the odd primes up to the total number of required prime forms, together with any odd prime factors of M. Put c=(Q−1)/2, take N an even multiple of MQ, and set A=N+c and B=c+1. Start with w+2 half-gaps, alternating A and B, with penultimate half-gap A and last half-gap B. The second word changes only its last half-gap, to B+2N.

The first difference row is constant N−1 in the first word; in the second, just its last value is N+1. The changing correction is the last comparison, because the signed differences there are N−1 (odd positive) and −(N+1) (odd negative). Row two is all zero except for a possible last 2. It is cap two with width w. Every later row is all zero except for the competing last 2, and all signed differences are even, so no further mod-four corrections differ. The first pivot has offset w and exactly w steps left to the apex; its Lucas coefficient there equals one.

To place this pivot at an arbitrary depth d, add d−1 common inverse rows using positive cumulative sums. For an output row y, choose a common positive x_0 and take x_(j+1)=x_j+y_j. All signed comparisons on each new row are negative, and the two rows' signed differences agree in parity. Their correction bits therefore agree. The only changed raw gap stays the last, and its difference stays 2N. This delay is exact, and the cap width is unchanged.

## Keep all congruence sheets and make the windows consecutive

The core gaps alternate opposite residues modulo every odd q dividing Q, because A+B=N+2c+1≡0. In a cumulative-sum inverse choose x_0≡−y_0/2 mod Q (and positive), which keeps the same opposite-residue property. Thus each block's prime offsets, obtained by summing twice the half-gaps, occupy at most two classes modulo each such q. The two lists of offsets agree entrywise modulo M because the only change, at their last offset, is 4N. All offsets are even.

Choose the separation H to be an even multiple of MQ exceeding the spans of both blocks. Put the selected type b_j at offsets jH. Their union still occupies at most two classes modulo any odd q dividing Q and one class modulo 2. For primes beyond the number of forms the cardinality alone gives admissibility. In particular all selected forms have an admissible odd translate with one common starting residue modulo M.

To force consecutive primes inside each block, for each unused even offset in its interval choose a distinct auxiliary prime larger than the entire union's span and not dividing 2MQH. Fix the translate to make that unwanted site zero modulo its auxiliary prime. None of the selected forms is then identically zero there, because all offsets differ by less than that prime. Also fix a permissible starting residue modulo M and oddness, using CRT. At every prime outside these restrictions the common coefficient is invertible and the original admissibility survives. Dickson applied to the selected affine linear forms now gives infinitely many translates with all selected sites prime; unused even-offset sites are composite for large translates, and the other unused sites are even. No primes are prescribed in the gaps between the disjoint blocks. This is the same logical upgrade as in [Gauss's wheel versus Dickson separation](https://github.com/eliottcassidy2000/math/commit/cec775e6c3cc18cfd3f572420c3be499ae6a4dc1), but with the exact magnitude, timing, and carry constraints retained.

None of this puts the windows on the prime-3 boundary. The arbitrary interior patterns, if granted by Dickson, still would not prove or disprove Gilbreath. In the [growing-wheel random model](https://github.com/eliottcassidy2000/math/commit/75d1c0d780589edfc9aef2360454bd7b4fe2f9f6) the dyadic *endpoint* residue is enough for the binary read after its cap theorem; these examples concern an even height that requires the next digit and an actual marked comparison. Likewise a [fixed-cut stochastic codebook](https://github.com/eliottcassidy2000/math/commit/b443dfac5775dd50474298c39d4f99a1c9f73733) is not a method for reconstructing this deterministic hidden carry from its matching tape.

## Replay

```js
// Certificate for admissible offsets only; does not declare them prime.
function prime(p){if(p<2)return false;for(let a=2;a*a<=p;a++)if(p%a===0)return false;return true;}
function pos(a,m){return (a%m+m)%m;}
function form(M,d,w,bits){
 const K=bits.length*(w+d+2), q=[];
 for(let p=3;p<=K;p+=2)if(prime(p))q.push(p);
 for(let p=3;p<=M;p+=2)if(M%p===0&&prime(p)&&!q.includes(p))q.push(p);
 const Q=q.reduce((v,p)=>v*BigInt(p),1n), mod=BigInt(M), N=2n*mod*Q;
 const c=(Q-1n)/2n,A=N+c,B=c+1n, inv2=(Q+1n)/2n;
 const common=Array.from({length:w+1},(_,i)=>(w-i)%2===0?A:B);
 const words=[common.concat(B),common.concat(B+2n*N)];
 for(let t=1;t<d;t++){
   for(let j=0;j<2;j++){
     const row=words[j], raw=[1n+pos(-row[0]*inv2-1n,Q)];
     for(const x of row)raw.push(raw.at(-1)+x);
     words[j]=raw;
   }
 }
 const offset=x=>{let t=0n;return [0n,...x.map(a=>t+=2n*a)]};
 const z=words.map(offset), H=2n*mod*Q*(1n+(z[1].at(-1)+z[0].at(-1))/(2n*mod*Q));
 const S=bits.flatMap((b,i)=>z[b].map(x=>x+BigInt(i)*H));
 if(S.length!==K||new Set(S.map(String)).size!==K)throw Error("geometry");
 if(z[0].some((x,i)=>pos(x-z[1][i],mod)))throw Error("same mod M");
 for(const t of q){const a=BigInt(t);if(new Set(S.map(x=>String(x%a))).size>2)throw Error("odd wheel");}
 if(S.some(x=>x%2n))throw Error("parity");
 const L=words[0].length;if(words[0].slice(0,L-1).some((x,i)=>x!==words[1][i]))throw Error("prefix");
 function evaluate(row){
  const flags=[];let cap;
  for(let t=1;t<L;t++){
    const diff=row.slice(1).map((x,i)=>row[i]-x);
    for(let j=0;j<diff.length;j++)flags.push([t,j,+(diff[j]<0n&&diff[j]%2n!==0n)]);
    row=diff.map(x=>x<0n?-x:x);
    if(t===d+1)cap=row.slice();
  }
  return {apex:row[0],flags,cap};
 }
 const [a,b]=words.map(evaluate);
 if(a.apex!==0n||b.apex!==2n||a.cap.length!==w||a.cap.some(x=>x>2n)||b.cap.some(x=>x>2n))throw Error("fold");
 const mark=a.flags.filter((x,i)=>x[2]!==b.flags[i][2]);
 if(mark.length!==1||mark[0][0]!==d||mark[0][1]!==w)throw Error("different carries");
 return S.length;
}
let cases=0;for(let M=1;M<=20;M++)for(let d=1;d<=8;d++)for(let w=2;w<=9;w++){
  if(form(M,d,w,[0,1,1,0,1])<=0)throw Error("case");
  cases++;
}
if(cases!==1280)throw Error("coverage");
```

## A full width-w row can carry w independent missing bits

The same CRT construction gives a stronger row statement. With the cap row and the whole ordered residue tape prescribed, **any** target row 2z at width w can be programmed, where z is an arbitrary binary word; the only comparison-correction bits that depend on z are at the specified depth d. In particular w bits are necessary in the worst case to reconstruct the whole cap row, and w marked bits suffice in this family. This is not a lower bound for reading a single apex.

Let epsilon be the unique binary word of length w+1 with epsilon_0=0 and epsilon_i XOR epsilon_(i+1)=z_i. In the core choose signed differences
```
        y_i-y_(i+1) = (-1)^i (-1)^epsilon_i (N−1+2 epsilon_i).
```
Take y_0 large enough for positivity and y_0≡c mod 2MQ, the same for all z. With N divisible by 2MQ these signed differences are −1,+1 alternately modulo 2MQ, independently of epsilon. Thus y_i alternates between c and c+1 modulo 2MQ, preserving the common mod-M tape and the opposite residues modulo each q|Q. The first difference row is N−1+2epsilon, so row two is exactly 2z. At the first difference the correction bits are (i mod 2) XOR epsilon_i; the first is fixed and the remaining w are a bijective chart. All following corrections vanish because the first row is entirely odd and subsequent rows are even. The same d−1 increasing cumulative inverses delay the chart, preserving the mod-2MQ tape and making every upstream correction independent of z. Any finitely requested bank of such rows can use one Q and one translate, using the same offset packing and Dickson argument. This programs an overlapping row, not merely isolated apices in separate packets.

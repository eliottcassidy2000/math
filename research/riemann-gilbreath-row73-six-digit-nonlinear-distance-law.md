# Exact nonlinear law for six row-73 digits at distance at least fifteen

In the [uniform translated-pair model](https://github.com/eliottcassidy2000/math/blob/921eaa588490ba42594ba45e12397ae9eeaf6871/research/heraclitus-gilbreath-row73-nonlinear-physical-digit-premium.md), every viable six-digit row-73 support needs 64 codewords. For every d≥15, writing e=d rounded up to even, the shortest nonlinear transmission length is exactly

    ceil(63 e / 32) − (e−d).

For example, distances 15,16,17,18 cost **31,32,35,36**. Distance 46 costs 91. After distance 15, adding 32 units of distance always costs 63 transmissions. This uses the existing six-digit bank unchanged. I do not classify distances 7–14 here.

## Proof

For 64 codewords each coordinate separates at most 32² pairs, while there are 64·63/2 unordered pairs. Consequently the length is at least ceil(63d/32). Appending overall parity to an odd-distance code raises the required distance by one, giving the stronger bound at odd d. The lower bound applies to arbitrary fixed Boolean reports because the full six-dimensional discrepancy set makes all 64 inputs pairwise conflicting.

For even e between 16 and 30, select 64 rows from the rows and negatives of a size-2e Hadamard matrix. This gives length 2e and distance e. For e=32 use the six-dimensional binary simplex code, length 63. For even e=34,36,…,46, normalize the first column of the size-2e Hadamard matrix to +1, delete it, and keep 64 rows. This gives length 2e−1 and distance e. Every listed length meets the pair-count bound. The consecutive even bases 16–46 cover all even residues modulo 32; add copies of the 63-column simplex, each adding exactly 32 to each distance, and puncture once for odd d.

The Hadamard bases use [Paley's constructions](https://doi.org/10.1002/sapm1933121311), tensor doubling, and two short Goethals–Seidel bases (orders 52 and 92). For order 92 see [Wallis's construction](https://doi.org/10.1017/S0004972700047079); both circulant bases are documented in [Sage's construction data](https://raw.githubusercontent.com/sagemath/sage/develop/src/sage/combinat/matrices/hadamard_matrix.py). The standalone JavaScript checks every Gram product of every listed matrix and all pair distances for d=15–120. This is finite observer mathematics, not a statement about the infinite prime conjecture.

```js
const seq=n=>Array.from({length:n},(_,i)=>i);
const legendre=q=>{const R=new Set(seq((q-1)/2).map(i=>(i+1)**2%q));return i=>i===0?0:R.has((i+q)%q)?1:-1;};
const I=q=>{const X=legendre(q);return seq(q+1).map(i=>seq(q+1).map(j=>!i||!j?1:i===j?-1:X(i-j)));};
function II(q){const X=legendre(q),C=seq(q+1).map(i=>seq(q+1).map(j=>i===j?0:!i||!j?1:X(i-j)));
 const P=C.map((r,i)=>r.map((v,j)=>v+Number(i===j))),M=C.map((r,i)=>r.map((v,j)=>v-Number(i===j)));
 return [...P.map((r,i)=>[...r,...M[i]]),...M.map((r,i)=>[...r,...P[i].map(x=>-x)])];
}
const dbl=H=>[...H.map(r=>[...r,...r]),...H.map(r=>[...r,...r.map(x=>-x)])];
function GS(ss){
 const m=ss[0].length, A=ss.map(s=>seq(m).map(i=>seq(m).map(j=>s[(j-i+m)%m]==="+"?1:-1)));
 const table=[[[0,1,0,0],[1,1,0,1],[2,1,0,1],[3,1,0,1]],[[1,-1,0,1],[0,1,0,0],[3,-1,1,1],[2,1,1,1]],[[2,-1,0,1],[3,1,1,1],[0,1,0,0],[1,-1,1,1]],[[3,-1,0,1],[2,-1,1,1],[1,1,1,1],[0,1,0,0]]];
 return table.flatMap(row=>seq(m).map(i=>row.flatMap(([a,s,t,r])=>seq(m).map(j=>{let k=r?m-1-j:j;return s*(t?A[a][k][i]:A[a][i][k]);}))));
}
const hs={32:dbl(dbl(dbl(dbl(dbl([[1]]))))),36:II(17),40:dbl(I(19)),44:I(43),48:dbl(I(23)),52:GS(['++++-++--+---','-+-++----++-+','--+-+++++-+++','--+-+++++-+++']),56:dbl(II(13)),60:I(59),68:I(67),72:dbl(II(17)),76:II(37),80:dbl(dbl(I(19))),84:I(83),88:dbl(I(43)),92:GS(['+-------++-+-+--+++++++','++--+--++++--++++--+--+','++---+-+-+-++-+-+-+---+','+----+--+--++--+--+----'])};
const verify=(Z,d)=>Z.length===64&&Z.every((x,i)=>x.length===Z[0].length&&Z.slice(0,i).every(y=>x.reduce((z,v,j)=>z+Number(v!==y[j]),0)>=d));
for(const [n0,H] of Object.entries(hs)){const n=Number(n0);if(H.length!==n||H.some((r,i)=>r.length!==n||r.some(x=>Math.abs(x)!==1)||H.slice(0,i).some(s=>s.reduce((z,x,j)=>z+x*r[j],0))))throw Error("bad Hadamard "+n);}
const parity=x=>x.toString(2).replaceAll("0","").length&1;
const simplex=seq(64).map(x=>seq(63).map(i=>parity(x&(i+1))));
const code=e=>{
 let q=0;while(e>46){e-=32;q++;}
 const H=hs[2*e];let C=e===32?simplex:e<=30?H.concat(H.map(r=>r.map(x=>-x))).slice(0,64):H.slice(0,64).map(r=>r.slice(1).map(x=>x*r[0]));
 if(e!==32)C=C.map(r=>r.map(x=>Number(x===-1)));
 return C.map((r,i)=>Array(q).fill(simplex[i]).flat().concat(r));
};
for(let d=15;d<=120;d++){const e=d+(d&1),C=code(e).map(r=>d&1?r.slice(1):r);if(!verify(C,d)||C[0].length!==Math.ceil(63*e/32)-(d&1))throw Error("distance "+d);}

```

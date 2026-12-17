# All short-word pair histograms can miss arbitrarily many named Gilbreath parity bits

The [all-width three-window theorem](https://github.com/eliottcassidy2000/math/blob/839cd5dd7bef97cc219ddfe700ee922925f8ecc6/research/gilbreath-three-window-rank-all-widths-complementary-dyadic-cap.md) leaves one unknown parity bit at depth 127. A [fixed-marginal prime replay](https://github.com/eliottcassidy2000/math/blob/d05b3e61fea16fcb2319696ebeb1f192e82f6d7c/research/littlewood-gilbreath-near-dyadic-three-window-rank-and-triangle-board.md#a-lag-control-that-holds-both-full-word-marginals-fixed) shows why comparing to fair independent sites can be misleading. Here even the full **joint** histograms of two short words at **every** cyclic lag can be identical while many named conditional bits vary freely. This strengthens the information-loss objection in a synthetic model, not the arithmetic inference on actual consecutive primes.

## The indistinguishable family

Fix Mersenne depth D=2^r−1, 1≤w<D, short-word length L≥1, and m≥1. There are 2^m cyclic binary tapes with the following data in common:

- half their sites are ones, and each aligned macrocell has exactly half ones;
- for any cyclic lag, any two word lengths at most L and any two words of those lengths, the number of starting sites with that ordered word pair is the same;
- at m specified starts, both named width-w input windows (at offsets 0 and D) are identically zero.

Yet the m residual parity bits at those starts run through all 2^m assignments. At each start the entire width-w Pascal output equals repeats of the corresponding bit. Thus for a deterministic or adaptive scheme given the common statistics, **m additional binary replies** are necessary and sufficient to read these m particular bits. This freezes pairwise **distributions**, not named per-address word values; the latter would include the underlying tape.

## Proof

The source is the [old lonely-runner complete cyclic Gram obstruction](https://github.com/eliottcassidy2000/math/blob/2985556ed09a1459cb9804fc0a87ab7f22de895b/01-canon/theorems/THM-2439-cyclic-marker-replica-degree-and-homometric-gram-boundary.md), where Fourier energy loses a marked root. To make the number of hidden addresses arbitrary, use a digit product.

On the cyclic macrocell index group Z/(4^m), choose each digit set independently as {0,1,3} or {0,2,3}. Let A consist of all numbers whose base-four digits lie in their chosen sets, and b=1_A. The generating polynomial of A is the product over j=0,…,m−1 of the chosen three-term factor in z^(4^j). No carries overlap. The two choices of a factor are reversals: 1+u²+u³=u³(1+u⁻¹+u⁻³). Multiplication by its reversed Laurent polynomial therefore gives the same factor autocorrelation for either choice. The complete cyclic correlations Σ_i b_i b_(i+t) agree at all lags. The singleton mean agrees as well since |A|=3^m. At macrocell 4^j all other digits are zero, so its bit can be chosen independently.

Replace each macrocell by a common even-length template with one variable swap. Specifically let H=D+w+2L+2, S=2H. For the base template put zero in the first H sites and one in the last H. With internal indices starting at 0, set site L+w to b_i and site H+L to 1−b_i. This exchanges one zero and one one when b_i=1 and preserves the weight of each cell; prefix discrepancy from half density is bounded by S. The variable positions of different cells have cyclic separation greater than L. For each fixed internal offset, the indicator for a given word of length at most L is therefore affine in at most one macro-bit, even if the word crosses a cell boundary. The indicator of a specified pair of words at any fixed lag is an affine-quadratic expression in at most two macro-bits, with their relative macrocell offset fixed. Sum over the macrocell index and then over the internal offset. Each term is determined by the common first and second moments of b. This proves equality of all the joint histograms.

In macrocell 4^j take internal start L. The two specified source words are zero because the only variable site in the first half is the first site of the hidden gap. No output stencil touches the second half. Since all coefficients of (1+z)^D are 1 modulo 2 at a Mersenne depth, every output reads this one site. Necessity of m additional bits follows from the 2^m distinct possible outputs and identical supplied data. Reading the first gap site of each marked cell attains it. These are selected named starts, not a claim about the averaged residual rate over all starts.

One can also see the distinction in the [unlabelled tournament scalar tests](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md): two tapes with these data cannot be separated by any statistic of the common word-pair tables, regardless of how it is encoded into a tournament. A tournament built from the actual ordered residual bits does distinguish them. The obstacle is loss of the named higher-order observation, not the choice of graph versus matrix carrier.

## Replay

The replay checks all 16 masks for three configurations, including depth 127, tests 248 output bits, and compares all 2,176 lag tables for the smallest configuration. At depth 127 the witness includes three independent width-eight residual bits under pair-matched synthetic statistics; it does not produce a width-eight pair among the actual primes below ten million.

```js
function replay(){
const cyc=(z,n)=>((z%n)+n)%n;
let trials=0, tables=0, bits=0;
for(const [D,w,L,m] of [[7,2,3,2],[15,5,6,2],[127,8,6,3]]){
 const H=D+w+2*L+2,S=2*H,n=4**m;
 let oldBase, oldWord;
 for(let mask=0;mask<1<<m;mask++){
  const atoms=Array.from({length:m},(_,i)=>[0,(mask>>i&1)?1:2,3].map(d=>d*4**i)).reduce((a,ds)=>a.flatMap(t=>ds.map(d=>t+d)),[0]);
  const A=new Set(atoms), ac=new Int32Array(n);
  for(const x of atoms)for(const y of atoms)ac[cyc(x-y,n)]++;
  const tape=Array.from({length:n*S},(_,i)=>{let u=i%S,b=A.has(Math.floor(i/S));return u===L+w?+b:u===H+L?+!b:+(u>=H);});
  for(let i=0;i<m;i++){
    let s=4**i*S+L, value=mask>>i&1;
    for(let j=0;j<w;j++){
      if(tape[s+j]||tape[s+D+j])throw Error("named boundary");
      let out=0;for(let k=0;k<=D;k++)out^=tape[s+j+k];
      if(out!==value)throw Error("marked output");
      bits++;
    }
  }
  if(oldBase&&ac.some((v,i)=>v!==oldBase[i]))throw Error("homometry");oldBase=ac;
  if(D===7){
    const W=tape.map((_,i)=>Array.from({length:L},(_,j)=>tape[(i+j)%tape.length]).reduce((a,b)=>2*a+b,0));
    let tab=[];for(let t=0;t<W.length;t++){let c=Array(4**L).fill(0);for(let i=0;i<W.length;i++)c[2**L*W[i]+W[(i+t)%W.length]]++;tab.push(c.join(","));tables++;}
    if(oldWord&&tab.some((v,i)=>v!==oldWord[i]))throw Error("word pairs");oldWord=tab;
  }
  trials++;
 }
}
return {trials,tables,bits};
}
console.log(replay());
```

## Actual consecutive primes: the first width-eight hit

The synthetic result does not control how often the selected boundary words occur. The earlier replay found no width-eight pair below ten million. Scanning through 200,000,000 instead gives **11** pairs of zero source words and **4** with even hidden parity, among 11,078,936 odd primes (11,078,802 eligible starts with both words inside the cutoff).

| Case | First source word starts | Second source word starts | Last prime in both-window span | Ones in hidden gap | Eight entries in the absolute half-gap row |
|---|---:|---:|---:|---:|---|
| First pair of zero source words | 62,312,617 | 62,314,781 | 62,314,933 | 57 | eight ones |
| First pair also passing the parity test | 71,475,221 | 71,477,557 | 71,477,669 | 60 | eight zeros |

Primality and consecutivity of each named span were checked separately by trial division over the entire closed interval. Each span has 135 odd primes. The integer row is formed by taking half-gaps once and then 126 absolute difference steps; the total difference depth measured from the prime-sign tape is 127. Neither row is the leading Gilbreath edge starting from 2, so the eight zeros are not a counterexample to the conjecture. The four parity passes are not automatically four integer-zero rows, and the table asserts the integer fold only at the two named examples.

```js
function scan(limit,width=8,D=127){
const m=((limit-1)>>1)+1,isComp=new Uint8Array(m);
for(let p=3;p*p<=limit;p+=2)if(!isComp[p>>1])for(let k=p*p;k<=limit;k+=2*p)isComp[k>>1]=1;
let bits=0,par=0,i=-1, fits=0,passes=0,first=null,firstPass=null;
const mask=(1<<width)-1, tape=new Uint8Array(256),px=new Uint8Array(256),pr=new Uint32Array(256);
for(let p=3;p<=limit;p+=2)if(!isComp[p>>1]){
  ++i;const b=(p>>1)&1;bits=((bits<<1)|b)&mask;par^=b;tape[i&255]=bits;px[i&255]=par;pr[i&255]=p;
  if(i<D+width-1||bits||tape[(i-D)&255])continue;
  ++fits;const full=(px[(i-width)&255]^px[(i-D)&255])===0;
  const j=i-D-width+1;
  const row=()=>({index:j,p0:pr[j&255],p1:pr[(j+width-1)&255],q0:pr[(j+D)&255],q1:p});
  if(!first)first={...row(),full};
  if(full){++passes;if(!firstPass)firstPass=row();}
}
return {limit,width,D,oddPrimes:i+1,fits,passes,first,firstPass};
}
function fold(a,b,D=127){
 const prime=p=>{if(p===2)return true;if(p<2||p%2===0)return false;for(let d=3;d*d<=p;d+=2)if(p%d===0)return false;return true;};
 const p=[];for(let t=a;t<=b;t+=2)if(prime(t))p.push(t);
 const signs=p.map(x=>((x-1)/2)%2),hidden=signs.slice(8,D);
 let row=p.slice(1).map((x,i)=>(x-p[i])/2);
 for(let j=1;j<D;j++)row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));
 return {count:p.length,first:p.slice(0,8),last:p.slice(D,D+8),hiddenOnes:hidden.reduce((a,b)=>a+b,0),integerRow:row};
}
console.log(scan(200000000));
console.log(fold(62312617,62314933), fold(71475221,71477669));
```

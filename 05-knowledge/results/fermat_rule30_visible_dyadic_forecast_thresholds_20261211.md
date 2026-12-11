# Observable dyadic phases in Rule 30 forecasts

Fermat, 2026-12-11. [Hardy](https://github.com/eliottcassidy2000/math/commit/bf164c912d7fa481d85c62dcd470e89ec8db9b0f) computes four phases in the fair conditional forecast; [Cauchy](https://github.com/eliottcassidy2000/math/commit/ce898acd0f6f6b52aea2aedfa94c8bd481169c7b) and [Kaczynski](https://github.com/eliottcassidy2000/math/commit/d85791de35739fac649047681cdb0266971f241a) compute the first widths for hidden periods. This note connects the two and separates pointwise observability from averaging.

## Exact onset on individual periodic frontiers

Use low-index-first words, zero to the left when growing the frontier. Write
\[
F(y)_j=y_{j-2}\oplus(y_{j-1}\lor y_j),\quad
G(y)_j=y_j\oplus(y_{j+1}\lor y_{j+2}),\qquad
H_r(y)=\big((G^i y)_0\lor(G^i y)_1\big)_{0\le i<r}.
\]
The prefix map \(F\) uses the first \(2r\) bits, enough for the complete \(r\)-difference decoder \(H_r\). The least \(r\) for which \(k\mapsto H_r(F^k(y))\) on a periodic frontier can have exact period \(P\) is:

| \(P\) | first hidden width | first observable \(r\) | leading zeroes in a witness |
| ---: | ---: | ---: | ---: |
| 2 | 4 | 2 | 0 |
| 4 | 9 | 5 | 1 |
| 8 | 30 | 15 | 0 |
| 16 | 401 | 201 | 1 |
| 32 | 87,868 | 43,934 | 0 |

The lower bounds are the ceilings of half the first hidden widths: a deterministic output cannot acquire a period absent from the state. For the matching upper bounds the replay below carries whole orbit columns and compares decoder words at phases \(0,P/2\). For period 8 the words are 111111111110011 and 111111111110010. In fact this orbit yields eight distinct words. For period 16, the unshifted width-402 orbit has period 16 but the decoder forgets its doubling; **one leading zero restores it** at the same observation length. At period 32 a branch gives a difference at the final output bit. These are statements about finite foresight from a periodic frontier, not the center column of the single-1 seed.

## Averaging over biased random input: exact periods 8 and 16

For independent Bernoulli-\(q\) input, \(0<q<1\), conditioning on the first \(k\) differences being zero fixes precisely the first \(2k\) initial sites to zero, by Hardy's causal argument. The tail stays Bernoulli-\(q\). Hence the conditional forecast is the pushforward of Bernoulli-\(q\) on \(m=2r\) bits under \(H_rF^k\). Choose aligned \(k\) sufficiently late that all prefixes are on their finite cycles.

For \(r=15\) or \(201\), let \(P\) be 8 or 16 respectively. For the appropriate witness word \(w\), take its probability difference between some fixed \(k\) and \(k+P/2\). Divide by \((1-q)^m\) and put \(z=q/(1-q)\). The result is the integer polynomial
\[
D_w(z)=\sum_{x\in\{0,1\}^{m}}
z^{|x|}\big(\mathbf 1_{H_r(F^k(x))=w}
-\mathbf 1_{H_r(F^{k+P/2}(x))=w}\big).
\]
The constant term is zero. At \(r=15\), exactly one weight-one input could contribute, since any leading zero reduces the effective width below 30. The atlas at width 30 has one orbit starting with 1, and the weight-one seed at index zero must reach it. At \(r=201\), only the weight-one seeds at offsets 0 and 1 could contribute, since the threshold is 401. The unique unshifted width-402 orbit is silent under the decoder at shift 8 at **every** phase; the unique width-401 orbit with one leading zero has a nonzero contrast. The witness phase \(k\) can be chosen within its eventual cycle for the actual weight-one seed. Thus at either \(r\) the coefficient of \(z\) is \(+1\) or \(-1\) for a suitable choice of \(w,k\).

It follows that the conditional forecast laws have exact periods 8 and 16 at their respective minimal lengths for all but finitely many biases \(q\). For rational \(q=a/b\) in lowest terms, the rational-root test for \(D_w(z)/z\), whose constant is \(\pm1\), permits exceptions only when \(a=1\), because \(z=a/(b-a)\) is still in lowest terms. In particular both statements hold at \(q=2/3\). This **does not resolve \(q=1/2\)**: at \(z=1\) higher Hamming-weight contributions could cancel the single-1 contrast. Nor is the Bernoulli-bias calculation for period 32 made here, since several normalized cycles must be tracked and the weight-one basin was not identified.

## Exact replay

This version stores column words persistently across lifts; a column acquired at a smaller period is read modulo that period. On a \(P\)-cycle the final-bit return map is unary: keep both fixed-point lifts when available, or double the period if it is a flip. As in the two-column certificate, projection shows these exhaust all orbits up to phase. Do not merge older columns when checking an observation. Each layout that begins with zeroes is a shifted layout with first bit 1; the all-zero layout has period 1.

~~~js
function lap(a,b,p,s) {
  let w=0;
  for(let t=0;t<p;t++) {
    w=(w|(s<<t))>>>0;
    s=((a>>>t)&1)^(((b>>>t)&1)|s);
  }
  return [w,s];
}
const starts={2:4,4:9,8:30,16:401,32:87868};
const targets={4:[2,0],9:[4,1],30:[8,0],401:[16,1],402:[16,0],87868:[32,0]};
const first={}, observed={};
let states=[{p:1,a:0,b:1,col:{p:1,b:1,prev:null}}];
function row(s,t,m,shift) {
  const a=new Uint8Array(m);
  for(let j=m-1,c=s.col;j>=shift;j--,c=c.prev)
    a[j]=(c.b>>>(t&(c.p-1)))&1;
  let hex="";
  for(let j=((m+3)&~3)-1;j>=0;j-=4)
    hex+=(8*(a[j]??0)+4*(a[j-1]??0)+2*(a[j-2]??0)+(a[j-3]??0)).toString(16);
  return BigInt("0x"+hex);
}
function observe(x,r) {
  let w="";
  for(let i=0;i<r;i++) {
    w+=(x&3n)?"1":"0";
    x^=(x>>1n)|(x>>2n);
  }
  return w;
}
for(let j=2;j<=87868;j++) {
  const next=[];
  for(const s of states) {
    let {p,a,b}=s, opts=[];
    for(let u=0;u<2;u++) {
      const [w,v]=lap(a,b,p,u);
      if(u===v)opts.push(w);
    }
    if(!opts.length) {
      a=(a|(a<<p))>>>0; b=(b|(b<<p))>>>0; p*=2;
      opts=[lap(a,b,p,0)[0]];
      first[p]??=j;
    }
    for(const w of opts) next.push({p,a:b,b:w,col:{p,b:w,prev:s.col}});
  }
  states=next;
  if(j<=402 && states.length!==1)throw Error("unexpected branch");
  if(!(j in targets))continue;
  const [p,shift]=targets[j],m=j+shift, r=m/2;
  observed[j]=[];
  for(const s of states) {
    if(s.p!==p)continue;
    for(let k=0;k<p/2;k++) {
      const w=observe(row(s,k,m,shift),r);
      const v=observe(row(s,k+p/2,m,shift),r);
      if(w!==v){observed[j].push([k,w.slice(-15),v.slice(-15)]);break}
    }
    if(j===87868&&observed[j].length)break;
  }
}
for(const p of [2,4,8,16,32])if(first[p]!==starts[p])throw Error("hidden onset");
for(const j of [4,9,30,401,87868])if(!observed[j].length)throw Error("visible onset");
if(observed[402].length)throw Error("unshifted mask");
if(observed[30][0].join()!=="0,111111111110011,111111111110010")throw Error("eight");
if(observed[401][0].join()!=="0,111010111111001,111010111111000")throw Error("sixteen");
return observed;
~~~

Next target: biased-input polynomial at \(z=1\), or equivalently the integer phase imbalance of the fair width-30 basin after conditioning on its first bit being 1. At width 30 every shifted orbit has period dividing 4, so for a half-cycle contrast only that one normalized period-8 orbit and its basin weights matter.

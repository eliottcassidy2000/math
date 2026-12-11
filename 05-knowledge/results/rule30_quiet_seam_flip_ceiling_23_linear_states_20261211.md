# A 15-step quiet seam forces a flip ceiling and a 23-dimensional memory lower bound

For a Rule 30 ray with a fixed leftmost input, mark a quiet increment by $1$ and a flip by $0$. Two precise limits follow from the [moving boundary clock](rule30_same_foot_quiet_run_nonmarkov_four_phase_20261211.md), extending [Fermat's forbidden four-symbol packet](fermat_rule30_characteristic_spatial_quiet_clumps_20261211.md):

* On **every** tape, fifteen quiet steps forbid twelve immediate flips, and fifteen is sharp. Fourteen quiet steps can be followed by twelve flips. After any specified quiet length $r\ge15$, eleven flips are still attainable.
* On iid fair tape, a particular fifteen-symbol packet after a quiet run has exact eventual period eight in the run length. Together with the sharp finite flip cutoff, this forces dimension at least **23** in any homogeneous linear representation of the ray's increment probabilities, even allowing signed real entries. In particular a finite hidden Markov model would need at least 23 states. This does not establish that any finite representation exists.

## The quiet seam and the two exact packet checks

The quiet event is exactly a zero right-tape prefix of length $2r$. Given it, take the next $2h$ bits as a word $x$ with low bit first. The boundary clock is
$$
 T_w(x)=((x\ll2)\mathbin{\mathrm{XOR}}((x\ll1)\mathbin{\mathrm{OR}}x))\bmod 2^w,\qquad w=2h.
$$
Read packet bit $t$ by testing whether bits $2t,2t+1$ of $T_w^{r+t}(x)$ are both zero. The formula is valid on every tape, since only the indicated finite causal cone matters.

At $h=12$, literal enumeration of all $2^{24}$ tails gives $32{,}768$ tails that produce twelve flips after $r=14$ quiet steps (for example $x=493$), and none at $r=15$. A longer quiet run would give the forbidden shorter pattern by starting the same ray later. For eleven flips, the width-22 state $x=2{,}963{,}987$ is on a four-cycle and gives the all-flip packet without further delay. For any $r$ take the preimage at distance $r$ on that same cycle and prepend the $2r$-zero halo. This gives the positive witness after arbitrarily long quiet, so the bound eleven is exact for every $r\ge15$.

For the eight-phase packet take $h=15$, quiet-bit word $010100001010101$ in chronological order (integer mask $21770$). The width-30 clock $T_{30}$ has no cycle of period exceeding eight, and all its states enter cycles by step 98. The short certificate does not scan a billion states for these dynamical facts. Enumerate recurrent prefixes in increasing width: for a prefix $x$ of least period $P$, advance both extensions by one bit through $T^P$. Their lower prefix returns to $x$; on the new bit the induced map is constant, identity, or transposition. A constant retains just its fixed extension with period $P$; the other cases retain both with period $P$ or $2P$. A transient bound increases by at most the largest recurrent prefix period, since after the prefix enters its orbit the one-bit extension needs at most one prefix circuit to reset or already be recurrent. Starting at width zero yields 106 recurrent states at width 30, maximum period 8 and transient bound 98. In particular every conditional packet probability has period dividing eight from then on.

For the selected packet, exact counts over the $2^{30}$ fair tails at $r=100,\ldots,107$ are
$$
 (33926052,81726060,40501280,71855936,41571420,104920468,85327840,77041856).
$$
The count is by a reduced ordered Boolean decision diagram, not sampling. Each symbolic state bit is a Boolean function of the input bits. Pointwise OR/XOR builds the actual clock, and the conjunction of the fifteen pair tests is the packet event. The count of a reduced node under a fair input is the average of its low and high child probabilities, because all other coordinates are independent; multiplying the root probability by $2^{30}$ produces the exact integer. All these dyadic values are exactly representable in the replay. The result has true period eight since the counts four steps apart differ.

## Eight nonzero modes plus fifteen vanishing steps

Let $M$ be the quiet transition in a real homogeneous linear representation. For each suffix $w$, its joint probability after $r$ quiet symbols is of the form $uM^r v_w$, with the same matrix for all suffixes. The probability of an $r$-quiet prefix is $4^{-r}$. For the selected fifteen-symbol packet the joint probability is therefore $4^{-r}$ times its period-eight conditional probability for all large $r$. Its eight Fourier coefficients are all nonzero. The sum is positive; the alternating sum is nonzero; the remainder of the count polynomial modulo $x^2+1$ has nonzero constant coefficient $c_0-c_2+c_4-c_6$; and modulo $x^4+1$ it has nonzero constant coefficient $c_0-c_4$. Since the last two polynomials are cyclotomic and the counts are integers, these remainders certify both primitive fourth modes and all four primitive eighth modes. A shift in the starting run length only multiplies each Fourier coefficient by a phase. Thus the resolvent entries for that suffix have eight distinct nonzero poles at the reciprocals of $(1/4)\exp(2\pi i j/8)$. Equivalently $M$ must have all eight of those nonzero eigenvalues.

For the suffix of twelve flips instead, the joint probability at $r=14$ is positive and for $r\ge15$ is zero. In a sequence $uM^r v$, the contribution from nonzero eigenvalues obeys an invertible linear recurrence (restrict $M$ to its nonzero spectral subspace). If it is eventually zero it is zero for all $r$. Therefore the positive $r=14$ entry requires a zero-eigenvalue Jordan block of size at least 15. Its generalized eigenspace is disjoint from the eight nonzero eigenspaces. This proves the bound 23, already for signed real linear representations. It measures exact probabilities rather than only the vocabulary of allowed words.

## Replay

The first check scans literally all 24-bit tapes at the two burst lengths. The recurrent-state ledger uses the triangular extension argument. The larger packet table uses exact Boolean functions instead of scanning all 30-bit tails explicitly.

```js
function manager(w){
  const v=[w,w],lo=[0,1],hi=[0,1], uniq=Array.from({length:w},()=>new Map()), memo=[new Map(),new Map()];
  const P=2**22;
  const node=(i,a,b)=>{
    if(a===b)return a;
    let key=a*P+b,addr=uniq[i].get(key);if(addr!==undefined)return addr;
    let ret=v.length;if(ret===P)throw Error("node cap");
    uniq[i].set(key,ret);v.push(i);lo.push(a);hi.push(b);return ret;
  };
  function f(a,b,q){
    if(a>b)[a,b]=[b,a];
    if(a===b)return q?a:0;
    if(!a)return b;
    if(a===1&&q)return 1;
    const key=a*P+b,old=memo[q].get(key);if(old!==undefined)return old;
    const i=Math.min(v[a],v[b]), al=v[a]===i?lo[a]:a, ah=v[a]===i?hi[a]:a,bl=v[b]===i?lo[b]:b,bh=v[b]===i?hi[b]:b;
    const ret=node(i,f(al,bl,q),f(ah,bh,q));memo[q].set(key,ret);return ret;
  }
  const OR=(a,b)=>f(a,b,1),XOR=(a,b)=>f(a,b,0),AND=(a,b)=>XOR(1,OR(XOR(1,a),XOR(1,b)));
  const zero=v.map(()=>0);
  let S=Array.from({length:w},(_,i)=>node(i,0,1));
  const T=A=>A.map((x,i)=>XOR(A[i-2]||0,OR(A[i-1]||0,x)));
  const countMemo=[0,1];
  function p(a){if(countMemo[a]!==undefined)return countMemo[a];return countMemo[a]=(p(lo[a])+p(hi[a]))/2}
  function inspect(B,h,q) {let E=1;
    for(let i=0;i<h;i++){{const F=OR(B[2*i],B[2*i+1]);E=AND(E,q>>i&1?XOR(1,F):F);}B=T(B);}
    return [E,p(E)*2**w];
  }
  return {get S(){return S},set S(a){S=a},T,inspect,size:()=>v.length};
}

function C(x,w){return ((x<<2)^((x<<1)|x))&((1<<w)-1)}
function read(x,w){
  let z=0;
  for(let t=0;t<w/2;t++){z|=+((x>>>(2*t)&3)===0)<<t;x=C(x,w)}
  return z;
}
let good14=0,good15=0,first=-1;
for(let x=0;x<1<<24;x++){
  let y=x;for(let j=0;j<14;j++)y=C(y,24);
  if(!read(y,24)){good14++;if(first<0)first=x}
  if(!read(C(y,24),24))good15++;
}
if(good14!==32768||good15!==0||first!==493)throw Error("literal burst");
let recurrent=[[0,1]],R=0,at22;
for(let w=1;w<=30;w++){
  R+=Math.max(...recurrent.map(z=>z[1]));
  const bit=1<<(w-1),newStates=[];
  for(const [x,p] of recurrent){
    let a=x,b=x|bit;
    for(let j=0;j<p;j++){a=C(a,w);b=C(b,w)}
    if(a===b)newStates.push([a,p]);
    else {
      const q=a===x?p:2*p;
      newStates.push([a,q],[b,q]);
    }
  }
  recurrent=newStates;
  if(w===22)at22=recurrent;
}
if(R!==98||recurrent.length!==106||Math.max(...recurrent.map(z=>z[1]))!==8)
 throw Error("recurrent ledger");
if(!at22.some(([x,p])=>x===2963987&&p===4&&read(x,22)===0))
 throw Error("eleven-flip witness");
const {T,inspect,size,S}=manager(30);let A=S,counts=[];
for(let r=0;r<=107;r++){
  if(r>=100)counts.push(inspect(A,15,21770)[1]);
  A=T(A);
}
if(counts.join()!=="33926052,81726060,40501280,71855936,41571420,104920468,85327840,77041856")
 throw Error("count table");
console.log({good14,good15,first,R,counts,dagNodes:size()});
```

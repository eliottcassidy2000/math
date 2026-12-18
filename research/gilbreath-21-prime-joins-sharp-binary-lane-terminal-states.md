# Exact Gilbreath terminal states for binary lanes and one integer carry

The [packed prime chain](https://github.com/eliottcassidy2000/abstract-structures/blob/0e419047335d335df8b4fd62564afe742234dea8/research/gilbreath-packed-15-phase-fault-prime-chain-through-2999999.md) computes the old integer prefix and then uses XOR. The following says exactly what can be compressed **at a cut**, once the designated lower lanes are binary. It does not allow an unknown integer input to be replaced by its parity before the cut.

## The 21 actual left endpoints

Write \(a_j\) for the old normalized right edge of half-gaps of consecutive odd primes, starting with \(3,5\), at a block's left endpoint. The true next half-gap is \(h_0\). The new right edge is
\[
h_{j+1}=|h_j-a_j|.
\]
Let \(d\) be one plus the last old index at height at least 2, or zero if there is none. Below are all starts with \(h_d>1\), from a replay of the 21 block starts. The final column is the first depth **at or after \(d\)** at which \(h\le1\); a temporary hit before \(d\) does not count.

| Left endpoint | Cut \(d\) | True \(h_d\) | Sustained binary entry |
|---:|---:|---:|---:|
|299993|4|2|6|
|408713|2|2|5|
|606811|8|9|22|
|928427|38|2|40|
|1169029|0|15|31|
|1382039|16|2|17|
|1488239|20|2|22|
|2247941|17|2|18|
|2847083|15|6|21|
|2993083|4|2|5|

At the other 11 starts the true entrance is already binary. The single common cut 78 suffices for both edges at every start in this finite bank (and the old edge at 1965289 makes 78 necessary as a uniform cut). In particular, at 1169029 the **whole old edge is binary** yet the next prime is 1169059, so \(h_0=15\), not its parity representative 1. The 14th one is consumed at depth 31; only then is the actual new edge binary. The two inputs do agree at the terminal depth, and indeed everywhere from depth 31 onward. Thus the same parity can certify the eventual value if enough ones are verified, but not the entry depth, an intermediate cap, or the next lane's ordered input. This is a real anchor of the wall chain, not a local window substituted for it.

## Sharp terminal-state theorem

Let \(b_0,\ldots,b_{n-1}\) be a binary tape and let \(r\ge1\) lower lanes enter at a given cut with \(x(0)=s\in\mathbf F_2^r\). Carry \(h(0)\) in the next lane is an arbitrary nonnegative integer. At site \(j\) use simultaneous updates
\[
x(j+1)=A x(j)+b_j e_1,\qquad h(j+1)=|h(j)-x_r(j)|,\qquad A=I+S,
\]
where \(S\) shifts coordinates one lane up, \(S e_i=e_{i+1}\) for \(i<r\) and \(S e_r=0\). These are the simultaneous new-right-edge recurrences over the same old binary region. Emerging extra sites at the end of the triangular strip can be handled by their literal updates after the cut calculation.

Set \(Q=2^{\lceil\log_2 r\rceil}\). With the zero lower input \(s=0\), let \(u_j=x_r(j;0)\), \(e=x(n;0)\), and
\[
D_q=\sum_{0\le j<n,\ j\equiv q\bmod Q}(-1)^{u_j}.
\]
Then \(e,D\) is an exact and minimal sufficient summary for the map \((s,h(0))\mapsto(x(n),h(n))\), at fixed \(n,r\): two tapes have the same terminal map if and only if their summaries coincide. The exact number of classes is
\[
2^{\min(n,r)}\prod_{q=0}^{Q-1}(m_q+1),
\qquad m_q=\#\{j:r\le j<n,\ j\equiv q\bmod Q\}.
\]

**Sufficiency.** By binary linearity \(x_r(j;s)=u_j+v_q\cdot s\) where \(v_q=e_r^{\mathsf T}A^q\): \(A^Q=I\). The number of ones that reach the integer lane is
\[
w(s)=\tfrac12\left(n-\sum_q D_q(-1)^{v_q\cdot s}\right).
\]
Zero acts trivially on \(h\); one acts by \(F(h)=|h-1|\). Hence \(h(n)=h(0)-w(s)\) if \(h(0)\ge w(s)\), and otherwise \((w(s)-h(0))\bmod2\). The lower lanes end at \(A^ns+e\).

**Necessity.** The lower exit for \(s=0\) gives \(e\). Reading the top exit at height \(n\) for every binary \(s\) gives every \(w(s)\). The row vectors \(v_q\) are distinct: their coordinates include \(\binom{q}{2^i}\bmod2\) for each \(2^i<r\), exactly the bits of \(q\) by \((1+X)^{2^i}=1+X^{2^i}\) in characteristic two. These distinct characters are orthogonal, so the sums give every \(D_q\). To count the summaries, \(u_j=0\) for \(j<r\); thereafter \(u_j\) is \(b_{j-r}\) plus a function of earlier bits, so every assignment to the remaining \(n-r\) positions is allowed. The unused last \(\min(n,r)\) bits contribute an independent injective triangular map to the lower exit \(e\), because \(e_1,Ae_1,\ldots,A^{r-1}e_1\) are independent. Each residue class has \(m_q+1\) possible balances independently. The replay tests 644490 input/output comparisons and all summary counts for \(1\le r\le6,\ 0\le n\le9\).

**Composition.** If a first block of length \(n\) has summary \((e,D)\) and a following block of length \(k\) has summary \((f,E)\), the lower exit becomes \(A^ke+f\). Add to \(D_{n+q\bmod Q}\) the quantity \(E_q(-1)^{v_q\cdot e}\) for each \(q\). Thus a joining register keeps a phase offset and a signed balance, not positions in the underlying word. For example \(r=3,n=21\) gives exactly \(8\cdot6\cdot5\cdot5\cdot6=7200\) terminal maps instead of \(2^{21}\) ordered tapes.

**What is not certified.** For \(h\ge2\), the first binary hit in the integer lane consumes the \((h-1)\)-st one of its actual driver. Its location is not in the class above: for \(r=1\), tapes 1100 and 0110 have the same lower exit and zero-input prefix-XOR one-count, hence identical terminal maps. At \(s=0,h=2\) their first binary hits are at depth 2 and depth 3 respectively. A select query (not another parity) restores that time. In fact, if the summary must return the first-hit time (or report no hit) for every entering height, no two tapes of length n can share the summary once the lower terminal output is also required. Take zero lower input and height k+1, for k=1,…,n. These queries recover the position of every one of u, hence the first max(n−r,0) old bits by the triangular recurrence. The lower exit recovers the remaining min(n,r) bits. Thus the exact state count jumps back to 2^n even when the lower lanes are binary. Nor does this theorem contradict [two unrestricted append inputs recovering the entire old binary edge](https://github.com/eliottcassidy2000/math/blob/95548a747f71ceb0be144eb41ef857515ed0ac46/research/heraclitus-gilbreath-binary-exit-state-two-append-identifiability.md): the latter allows the lower lane to enter nonbinary. No uniform cut 78 beyond the finite bank, nor a proof of Gilbreath, follows.

## Replay

Run the following with Node. The first part takes the exact `fastTape` routine from the cited packed-chain computation; the current audit independently rechecks the carry using literal absolute differences. The second part verifies the finite terminal-map comparisons and census.

~~~js
function fastTape(n){
 let x=new Int32Array(n),y=new Int32Array(n),s=new Uint32Array((n+63)>>5),t=new Uint32Array((n+63)>>5), hot=0,len=0;
 const get=i=> i<hot?x[i]:(s[i>>5]>>>(i&31))&1;
 function push(k){
   let j=0,v=k,last=0;
   while(j<len&&(j<hot||j%32||v>1)){
    y[j]=v;if(v>1)last=j+1;
    const q=j>>5,bit=j&31;
    if(!bit)t[q]=0;
    t[q]|=(v&1)<<bit;
    v=Math.abs(v-get(j));j++;
   }
   if(j===len){
    y[j]=v;if(v>1)last=j+1;
    const q=j>>5,bit=j&31;if(!bit)t[q]=0;t[q]|=(v&1)<<bit;
   }else{
    let q=j>>5;
    for(;j<len;j+=32,q++){
      let w=s[q];w^=w<<1;w^=w<<2;w^=w<<4;w^=w<<8;w^=w<<16;
      w^=-v;
      t[q]=(w<<1)|v;v=w>>>31;
    }
    if(j===len)t[q]=v;
   }
   [s,t]=[t,s];[x,y]=[y,x];hot=last;len++;
 }
 return {get,push,hot:()=>hot,len:()=>len};
}

const n=3000000, starts=[299993,353917,408713,463781,525397,606811,679891,928427,1005679,1073383,1169029,1258871,1382039,1488239,1545007,1965289,2075867,2247941,2735581,2847083,2993083];
const sieve=new Uint8Array(n), primes=[];
for(let p=3;p<n;p+=2)if(!sieve[p]){
 primes.push(p);
 if(p*p<n)for(let j=p*p;j<n;j+=2*p)sieve[j]=1;
}
const edge=fastTape(primes.length), hot=[];
let uniform=0;
for(let i=1;i<primes.length;i++){
 edge.push((primes[i]-primes[i-1])/2);
 if(!starts.includes(primes[i]))continue;
 const d=edge.hot();
 let h=(primes[i+1]-primes[i])/2, last=h>1?0:-1, incoming;
 for(let j=0;j<=edge.len();j++){
  if(j===d)incoming=h;
  if(h>1)last=j;
  if(j<edge.len())h=Math.abs(h-edge.get(j));
 }
 uniform=Math.max(uniform,d,last+1);
 if(incoming>1)hot.push([primes[i],d,incoming,last+1]);
}
const expected=[[299993,4,2,6],[408713,2,2,5],[606811,8,9,22],[928427,38,2,40],[1169029,0,15,31],[1382039,16,2,17],[1488239,20,2,22],[2247941,17,2,18],[2847083,15,6,21],[2993083,4,2,5]];
if(uniform!==78 || JSON.stringify(hot)!==JSON.stringify(expected))throw Error("prime audit");
console.log(hot);

function advance(s,h,b){for(const a of b){h=Math.abs(h-s.at(-1));s=s.map((x,i)=>x^(i?s[i-1]:a))}return [s,h]}
function sig(r,b){let Q=1;while(Q<r)Q*=2;let s=Array(r).fill(0),D=Array(Q).fill(0);
for(let j=0;j<b.length;j++){D[j%Q]+=1-2*s.at(-1);s=s.map((x,i)=>x^(i?s[i-1]:b[j]));}return [s,D]}
function present(r,b,s,h){const [e,D]=sig(r,b);let z=e.slice(),T=s.slice(),W=0;
for(let q=0;q<D.length;q++){W+=(1-2*T.at(-1))*D[q];T=T.map((x,i)=>x^(i?T[i-1]:0))}
for(let j=0;j<b.length%D.length;j++)s=s.map((x,i)=>x^(i?s[i-1]:0));
let w=(b.length-W)/2;return [z.map((x,i)=>x^s[i]),h>=w?h-w:(w-h)%2]}
let total=0;
for(let r=1;r<=6;r++)for(let n=0;n<=9;n++){
 let Q=1;while(Q<r)Q*=2;const m=Array(Q).fill(0);for(let j=r;j<n;j++)m[j%Q]++;
 let found=new Set;
 for(let k=0;k<2**n;k++){let b=Array.from({length:n},(_,j)=>(k>>j)&1);found.add(JSON.stringify(sig(r,b)));
 for(let t=0;t<2**r;t++){const s=Array.from({length:r},(_,j)=>(t>>j)&1);
 for(const h of [0,1,2,n,n+1]){if(JSON.stringify(advance(s,h,b))!==JSON.stringify(present(r,b,s,h)))throw Error([r,n,k,t,h]);total++}}}
 if(found.size!==2**Math.min(n,r)*m.reduce((a,x)=>a*(1+x),1))throw Error([r,n,found.size]);
}console.log(total);
~~~

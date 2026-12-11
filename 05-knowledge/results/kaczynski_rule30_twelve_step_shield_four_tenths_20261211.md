# Rule 30's twelve-step fair shield retreats slower than two fifths

Extend Shannon's [fixed-width protected-prefix certificate](https://github.com/eliottcassidy2000/math/commit/065c826774f5453004f62bd3234ad1a9756d18c7)
and Euler's ambiguity trie. With width twelve, the certified
per-step retreat lies between 0.399854110114 and 0.399854196778.
Consequently the same zero-error prefix reader on fair input
requires at most \(n+1.399854197T+O(1)\) expected queries in the
width/horizon regime of Shannon's result. This is a universal
shield against changes to the unread suffix of that fair input,
not a single-seed center-column theorem.

## Two bottom-up recursions remove the per-width factors

In the bit ordering with earliest input at the low bit, form the
single-cell truth tables \(A_t\) recursively. \(A_0\) reads one
bit, and \(A_t\) on \(2t+1\) input cells is the Rule 30 rule
applied to the three overlapping \(A_{t-1}\) values.
All the tables through width \(w\) therefore take a geometric
sum of \(O(4^w)\) work, not \(w\) full evolutions per word.

Build Euler's unanimity trie for that one output bit. Its node
\(U_\ell(x)\) is 0 or 1 if all completions of the known
\(\ell\)-bit prefix \(x\) agree, and 2 otherwise. To construct
the full shield table, keep a second table of certified prefix
lengths and words. At state \((\ell,x)\), if \(U_\ell(x)=2\),
record zero length. Otherwise append the record for
\((\ell-1,x\operatorname{>>>}1)\) after the first certified bit.
The output one site further right drops exactly the earliest
known input. Stop at \(\ell=w\), then read the records at
\(\ell=2w\). This is another geometric sum of \(O(4^w)\),
and keeps exact joint prefix information even though only
one unanimity trie was used.

## Exact certificate

Let \(H\) be an integer potential on suffix states and use scale
\(10^6\). The replay computes integer lower and upper values of
\[
 2^{2w}\big(10^6 E[\text{retreat}\mid S]
              +E[H(S')\mid S]-H(S)\big)
\]
over **all** states. Divide each numerator by \(w2^{2w}10^6\)
to obtain per-step rates; summing the inequality telescopes the
potential. These are certificates, not numerical eigenvalues.

| Width | Minimum numerator | Maximum numerator |
|---:|---:|---:|
| 10 | 4,269,872,394,528 | 4,269,873,561,600 |
| 11 | 18,608,967,173,632 | 18,608,971,996,672 |
| 12 | 80,501,265,286,528 | 80,501,282,734,080 |

The eleven-step result also agrees with a separate slower
trie enumeration using a longer numerical iteration before
rounding the potential. At width 12 the potential oscillation
divided by \(10^6\) is \(8.523629\). Hence the per-block corrected
reward lies in an interval of length at most \(12+8.523629\).
The conditional Hoeffding bound applies to the sum of corrected
rewards after subtracting their conditional means. For any
\(B\) predetermined candidate starting cuts, after \(m\) full
blocks a union bound thus gives simultaneous retreat at most
\[
   12m\,v+8.523629+
      20.523629\sqrt{(m/2)\log(B/\varepsilon)}
\]
with probability at least \(1-\varepsilon\), where \(v\) is the
certified rate upper bound. Candidate cuts need not be independent.

The last check bounds all integers used to certify the row
inequality strictly below the IEEE exact-integer threshold.
The floating iteration serves only to find a test potential.

~~~js
function certify(w) {
  const W=1<<(2*w), L=1<<w, N=2*L-1;
  const next=new Uint16Array(W), retreat=new Uint8Array(W);
  let truth=Uint8Array.of(0,1);
  for(let t=1;t<=w;t++){
    const n=1<<(2*t+1), mask=(n>>2)-1, arr=new Uint8Array(n);
    for(let x=0;x<n;x++)
      arr[x]=truth[x&mask]^(truth[(x>>>1)&mask]|truth[(x>>>2)&mask]);
    truth=arr;
  }
  const trie=[];trie[2*w+1]=truth;
  for(let l=2*w;l>w;l--){
    const n=1<<l,old=trie[l+1],cur=trie[l]=new Uint8Array(n);
    for(let x=0;x<n;x++)cur[x]=old[x]===old[x+n]?old[x]:2;
  }
  let len=new Uint8Array(1<<w), pref=new Uint16Array(1<<w);
  for(let l=w+1;l<=2*w;l++){
    const n=1<<l,t=trie[l],a=new Uint8Array(n),b=new Uint16Array(n);
    for(let x=0;x<n;x++)if(t[x]<2){a[x]=1+len[x>>>1];b[x]=t[x]|(pref[x>>>1]<<1);}
    len=a;pref=b;
  }
  for(let x=0;x<W;x++){retreat[x]=w-len[x];next[x]=(1<<len[x])-1+pref[x];}
  const H=new Float64Array(N), row=new Float64Array(N);
  function batch(bias,mult) {
    const base=L-1, chunk=W/L;
    for(let i=0;i<L;i++){
      let a=0;
      for(let x=i*chunk,end=(i+1)*chunk;x<end;x++)
        a+=mult*retreat[x]+bias[next[x]];
      row[base+i]=a;
    }
    for(let i=base-1;i>=0;i--)row[i]=row[2*i+1]+row[2*i+2];
  }
  for(let t=0;t<60;t++){
    batch(H,1);
    const center=row[0]/W;
    for(let i=0,len=W,span=1;i<N;len>>=1,span<<=1)
      for(let end=i+span;i<end;i++)H[i]=row[i]/len-center;
  }
  const scale=1e6;
  for(let i=0;i<N;i++)H[i]=Math.round(H[i]*scale);
  batch(H,scale);
  let lo=Infinity,hi=-Infinity;
  for(let i=0,len=W,span=1;i<N;len>>=1,span<<=1){
    for(let end=i+span;i<end;i++){
      const num=(row[i]-len*H[i])*(W/len);
      if(!Number.isSafeInteger(num))throw Error("unsafe integer");
      lo=Math.min(lo,num);hi=Math.max(hi,num);
    }
  }
  if ((Math.max(...H.map(Math.abs))+w*scale)*W*2>=2**53)
    throw Error("possible inexact intermediate");
  return {w,lo,hi,speed:[lo/(w*W*scale),hi/(w*W*scale)]};
}
for(const w of [10,11,12])console.log(certify(w));
~~~

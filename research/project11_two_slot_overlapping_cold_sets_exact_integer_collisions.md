# Overlap of the two cold Smith sets controls the last cycle collision

The [disjoint equal-size calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2b1978c3fecded703361dbd23f5a6670389bee39/notes/project11-two-slot-disjoint-cold-cycles-last-collision.md) extends to arbitrary overlapping nonempty sets \(U,V\), assuming there is a label outside their union. There is a parity change at **exact alignment**: with odd \(K\), identical cold sets can never hide opposite cycle parities at integer precision, even if cycle counts do collide.

Keep the same ordered Smith valuations: \(0\) on \(U\) and \(K\) elsewhere in the first slot, \(K\) on \(V\) and \(2K\) elsewhere in the second. Let \(m\) be the number of labels, \(A=\max(|U|,|V|)\), \(B=\min(|U|,|V|)\), and \(w=|U\cap V|\). All slots are live at \(N>2K\).

## Exact extrema with overlapping labels

For a cycle partition with \(c\) blocks let \(q\) count cold incidences, giving a block one count if it lies in \(U\) and another if it lies in \(V\). The saving remains
\[
 (2N-3K)c+Kq.
\]
At fixed \(c\),
\[
 q_{\max}(c)=\min\{2(c-1),\,c-1+w,\,A+B\},\qquad
 q_{\min}(c)=(A-(m-c))_+ +(B-(m-c))_+.
\]
For the maximum reserve a block for an outside label and use overlap singletons first, then single-color singletons. Once every cold label is a singleton, distribute outside labels into the remaining blocks. For the minimum, start with singletons and let \(m-c\) merges occur. Each merge reduces the count in each slot by at most one. To attain both lower bounds at once, merge the overlap singletons one at a time into a fixed outside-rooted block, then pair distinct singletons of \(U\setminus V\) and \(V\setminus U\), then merge leftovers of the larger color into the outside-rooted block. After all cold incidences disappear, further merges cannot recreate them.

Let \(T=\max_{1\le c<m}(q_{\max}(c)-q_{\min}(c+1))\). To compute it without scanning, clamp \(A+B-w+1\) to the interval \([m-A-1,m-B-1]\), then clamp the result to \([1,m-1]\), and use that index \(c\). Before the first kink of \(q_{\min}(c+1)\) the difference is nondecreasing. Between its kinks the loss per step is one while the gain in \(q_{\max}\) is \(2,1,0\) in sequence, with its last kink at \(A+B-w+1\). After the second kink the loss per step is two.

For equal sizes \(A=B=k\), this reduces to the simple overlap law
\[
 T=\min\{2D,D+w,2k\},\qquad D=m-k-2,
\]
whenever \(m-k-1\ge1\). This covers all equal-size cases with an outside label except the degenerate \(k=m-1\) case, for which no saturated collision is possible.

## Last integer collision, and when parity is visible anyway

If \(U\ne V\), or \(K\) is even, use \(T^*=T\) unless \(K\) is odd and \(T\) is even, in which case use \(T-1\). If \(T^*\le1\) there is no saturated collision. Otherwise the last collision is
\[
 N=\frac{(3+T^*)K}{2},
\]
and opposite parities collide there. For cycle-count excess \(\ell\ge2\), monotonicity of \(q_{\min}\) bounds the normalized cold gap by \(T/\ell\), so these excesses cannot beat the stated adjacent-count witness. In the parity correction \(T-1\), decrease a maximizing \(q\) by one: if there is a used overlap singleton and an unused exclusive label, exchange them; if there are no overlap labels and not all cold labels are used, choose a used and an unused label of opposite single colors and merge the unused one into the used singleton. Otherwise every cold label can already be selected, and an outside singleton can replace one used exclusive singleton by splitting an outside block. These moves preserve the block count and lose exactly one cold incidence. They apply at the maximizing count when \(U\ne V\) and \(T\ge2\): at least one counted singleton exists and the count is below \(m\).

If \(U=V\) and \(K\) is odd, no pair with odd cycle-count excess can collide at integer \(N\): \(q\) is even, but \(2N-3K\) is odd. For exact cycle counts an even-excess collision is still possible. Write \(k=|U|\), \(D_2=\max(0,\min(k,m-k-3))\), and let \(D_2^*\) be the largest odd integer at most \(D_2\). There is no saturated collision if \(D_2^*\le1\); otherwise the last one is \((3+D_2^*)K/2\), with cycle-count excess two. To verify this, use the one-slot cold count \(q/2\). For excess two its maximum gap is \(D_2\), at \(c=m-k-2\), by the same kink argument. To get the next smaller gap replace one counted low singleton by an outside singleton; when the gap is at least two there are at least five outside labels, so the maximizing partition can keep at least two outside labels together. Excess four and above gives normalized two-slot gap at most \(D_2/2\), so cannot beat the odd rounding. Odd excesses remain forbidden.

For example \(m=7,k=2\) and odd \(K\) give opposite-parity collisions through \(3K\) with disjoint low sets, but **no saturated cycle-count collision at all** with aligned sets. Same marginals, different information. At \(m=9,k=3\) and odd \(K\), aligned slots do hide cycle counts through \(3K\) while parity is visible throughout. If \(K\) is even, alignment can instead delay the last parity collision, as in the six-label example. Parity and full cycle count therefore have genuinely different precision budgets.

The [scalar last-collision calculation](https://github.com/eliottcassidy2000/math/blob/87d61529139c9f74c7d731f4393365c5b2d46b6c/research/project11-weighted-cycle-last-precision-collision.md) suggested optimizing adjacent-count offsets before checking integer saturation. The [fixed Smith slot atlas](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2be15493e45615e61cae92aefa559ebb7f16d65d/notes/project11-fixed-smith-slot-precision-frontier.md) retains the named cross-slot labels. The [Gilbreath shared collar](https://github.com/eliottcassidy2000/math/blob/d10423da143ab74b7c86d63de47df4296e4ed301/research/gilbreath_mixed_collar_slide_exact_shared_flag.md) is a separate example where a target-specific distinction survives after a more detailed report has collided. This is a split cycle model, not an identification of a source-selected pivot.

## Replay of 1,060 small cases

~~~js
function parts(m){const P=[];function go(i,A){if(i===m){P.push(A.slice());return;}for(let j=0;j<A.length;j++){A[j]|=1<<i;go(i+1,A);A[j]^=1<<i;}go(i+1,A.concat(1<<i));}go(0,[]);return P;}
const pop=x=>x.toString(2).replaceAll("0","").length;
function data(m,U,V,P){const S=Array.from({length:m+1},()=>new Set());for(const A of P)S[A.length].add(A.reduce((s,x)=>s+Number((x&U)===x)+Number((x&V)===x),0));return S.map(a=>[...a].sort((a,b)=>a-b));}

function prediction(m,A,B,w,K){
 if(A<B)[A,B]=[B,A];
 if(A===B&&A===w&&K%2){const d=Math.max(0,Math.min(A,m-A-3));const t=d-(d%2===0);return [t>1?(3+t)*K/2:2*K,2*K];}
 let C=Math.min(m-1,Math.max(1,Math.max(m-A-1,Math.min(m-B-1,A+B-w+1))));
 const d=C-1,T=Math.min(2*d,d+w,A+B)-Math.max(0,A-(m-C-1))-Math.max(0,B-(m-C-1));
 const t=T-Number(K%2===1&&T%2===0);
 return t>1?[(3+t)*K/2,(3+t)*K/2]:[2*K,2*K];
}
let tested=0;
for(let m=3;m<=8;m++){const P=parts(m);for(let w=0;w<=m;w++)for(let u=0;u+w<m;u++)for(let v=0;v+u+w<m;v++){if((!w&&(!u||!v)))continue;const U=(1<<(w+u))-1,V=((1<<w)-1)|(((1<<v)-1)<<(w+u)),S=data(m,U,V,P);for(let K=1;K<=4;K++){let last=2*K,lastOdd=2*K;
 for(let N=2*K+1;N<=(m+3)*K;N++){const mp=new Map;for(let c=1;c<=m;c++)for(let q of S[c]){const F=(2*N-3*K)*c+K*q,a=mp.get(F)??0;if((a&~(1<<c)))last=N;if(a& (c%2?0x5555:0xaaaa))lastOdd=N;mp.set(F,a|(1<<c));}}
 const pred=prediction(m,w+u,w+v,w,K);if(last!==pred[0]||lastOdd!==pred[1])throw Error([m,w,u,v,K,last,lastOdd,pred]);tested++;
}}}console.log({tested});
~~~

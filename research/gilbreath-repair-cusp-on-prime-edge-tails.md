# The two cusp coefficients on actual prime-edge tails

This is a **finite exact replay** of the [two fixed-deficit repair scores](https://github.com/eliottcassidy2000/math/blob/da08353a10427e82014b940c29ee8dca5304c05c/research/gilbreath-pascal-repair-cusp-dyadic-mantissa.md) on actual consecutive-prime right edges. It does not treat overlapping prime rows as independent and does not assert a limiting prime law or that any repaired word would occur on the prime tape.

Roll the ordinary difference edge from primes 2,3 through 200,000. For each dyadic width P, read the last P even half-entries at every odd-prime endpoint with total even length at least 2P; include a window only if it is in the certified binary tail (past the actual last entry >1 of that integer edge). In the resulting finite range no requested window was excluded. The largest last-hot half-entry index was 63 (zero-based). Translate each P-bit window by the packet template, flipping its first and last bits as in the exact congruence criterion.

For deficit k=1, write S for the sum of all translated bit signs and call M₁=|S|. For k=3 split the P positions by index mod 4 and sum the signs as S₀,…,S₃. The repetition factorization gives exactly

    M₃ = Σ |S_r| − 2·min |S_r| · 1_(an odd number of S_r are negative).

Zeros need no distinction in the latter parity since the correction then costs zero. The connection to actual repair distance on that window is D_(P,P−k)=P/2−M_k/2. These are integer measurements, not Monte Carlo prime data. Divide the mean deficit by sqrt(kP) for comparison to the Gaussian cusp convention.

    P      eligible rows     sum M1   sum M3    prime k=1  uniform k=1   prime k=3  uniform k=3
    64        17,855         114,698  208,498    .401491      .397387     .421368      .420200
    256       17,471         224,944  409,128    .402352      .398553     .422504      .422190
    512       16,959         307,480  559,580    .400638      .398748     .420956      .422512
    1024      15,935         409,406  747,326    .401441      .398845     .423075      .422671

Uniform references use the *finite* binomial laws at the same P. For k=3, independent column-sign sums give E M₃=4E|S₀|−E min|S_r|, and the latter expectation is a sum of fourth powers of binomial tails. The two prime scores separate in the same direction as the uniform cusp in all four rows. The numerical proximity is descriptive: adjacent windows overlap, and the cutoff certifies only their binary values, not iid parity or incoming carry 1. A direct next test should compare conditional laws given actual incoming carry and fixed tape addresses, rather than attach sampling error bars to this overlapping census.

```js
function run(N=50000){
const sieve=new Uint8Array(N+1),P=[];for(let p=2;p<=N;p++)if(!sieve[p]){P.push(p);for(let j=p*p;j<=N;j+=p)sieve[j]=1;}
const Wlist=[64,256,512,1024],ans=Wlist.map(W=>({W,rows:0,k1:0,k3:0,first:0,last:0})),E=new Int32Array(P.length);let L=0,maxHot=0,bad=0;
for(let i=2;i<P.length;i++){
 let x=(P[i]-P[i-1])/2,hot=-1;
 for(let j=0;j<L;j++){const old=E[j];E[j]=x;if(x>1)hot=j;x=Math.abs(x-old);}
 if(x>1)throw Error('apex at '+P[i]);E[L++]=x;maxHot=Math.max(maxHot,hot);
 for(const a of ans){const {W}=a;if(L<2*W)continue;if(hot>=L-W){bad++;continue;}
  const s=[0,0,0,0];for(let j=0;j<W;j++)s[j%4]+=1-2*(E[L-W+j]^+(j===0||j===W-1));
  const m=Math.min(...s.map(Math.abs)),sum=s.reduce((a,b)=>a+b,0);
  a.k1+=Math.abs(sum);a.k3+=s.reduce((a,b)=>a+Math.abs(b),0)-(s.filter(x=>x<0).length%2?2*m:0);
  a.rows++;if(!a.first)a.first=P[i];a.last=P[i];
 }
}
function ref(W){
 function law(n){
  let eq=1n;const den=1n<<BigInt(n);const ps=Array(n+1).fill(0);
  for(let k=0;k<=n;k++){ps[Math.abs(2*k-n)]+=Number((eq<<55n)/den)/2**55;eq=eq*BigInt(n-k)/BigInt(k+1);}
  return ps;
 }
 const full=law(W), part=law(W/4),e1=full.reduce((s,v,i)=>s+i*v,0),eabs=part.reduce((s,v,i)=>s+i*v,0);
 let tail=1,emin=0;for(let j=1;j<=W/4;j++){tail-=part[j-1];emin+=tail**4;}
 return [e1/(2*Math.sqrt(W)),(4*eabs-emin)/(2*Math.sqrt(3*W))];
}
return {N,n:P.length,maxHot,bad,ans:ans.map(a=>[a.W,a.rows,a.first,a.last,a.k1,a.k3,a.k1/(2*Math.sqrt(a.W)*a.rows),a.k3/(2*Math.sqrt(3*a.W)*a.rows),...ref(a.W)])};
}
const actual=run(200000);
const observed=actual.ans.map(r=>[r[1],r[4],r[5]]);
if(JSON.stringify(observed)!==JSON.stringify([[17855,114698,208498],[17471,224944,409128],[16959,307480,559580],[15935,409406,747326]])||actual.bad!==0||actual.n!==17984||actual.maxHot!==63)throw Error(JSON.stringify(actual));
console.log(actual);
```

Archive comparisons: the [Moore synchronized repair](https://github.com/eliottcassidy2000/math/blob/f4fdafb7fb5edf2f7eecd6fca6734f824c97e069/05-knowledge/results/moore57_quadratic_tensors_20261125/55-13-33-SYNCHRONIZED-REPAIRS.md) keeps a physical triple rather than three pair projections; the [Stern–Brocot depth character](https://github.com/eliottcassidy2000/math/blob/f4fdafb7fb5edf2f7eecd6fca6734f824c97e069/01-canon/theorems/THM-4059-stern-brocot-depth-packet-character-and-divisor-star-convolution.md) keeps an actual packet address under inversion; and the [scissors/tournament census](https://github.com/eliottcassidy2000/math/blob/f4fdafb7fb5edf2f7eecd6fca6734f824c97e069/05-knowledge/results/equidecomposability_dehn_tournament_s599v.out) distinguishes equal counts from equal decompositions. They motivate retaining the four named columns here; none implies the numerical agreement above.

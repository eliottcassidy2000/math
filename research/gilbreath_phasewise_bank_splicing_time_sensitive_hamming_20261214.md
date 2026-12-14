# Prime-sign templates can switch cofactor banks by phase, not by time

A sparse cofactor turns a row's parity into a periodic prime-sign prediction away from certain mixed rails. The [mixed-column footprint](https://github.com/eliottcassidy2000/abstract-structures/blob/b10c972d2c2095d70c024543ada315c7945d99c0/abstract-concepts/gilbreath-mixed-color-residue-rails-sparse-sign-cofactor.md) counts which rails can fail; the [time antiderivative](./heraclitus_gilbreath_phase_time_antiderivative_hamming_transport_20261214.md) counts how long they actually fail. Splicing several such predictions gives an exact bank-wise selector and a joint, time-sensitive spectral obstruction. No independent-error model is needed.

Let \(I\) be a contiguous interval of \(M\) sign ranks, written with local starts \(0,\ldots,M-1\). For bank \(j\), take \(Q_j\mid1+S^{D_j}\) in characteristic two, \(C_j=(1+S^{D_j})/Q_j\), and \(D_j\mid D\). Put \(y_j=Q_jx\) on complete stencils. Choose a predicted output \(t_j\) constant on each \(D_j\)-rail; for the footprint version take its actual constant value on each unmixed rail, and for a deterministic replay take majority on every rail, ties zero. From the actual first \(D_j\) signs, extend a template \(T_j\) with rail twist \(C_jt_j\), giving period \(2D_j\). Its error \(e_j=x+T_j\) is the cumulative XOR, with zero first \(D_j\) entries, of the rail transitions \(C_j(y_j+t_j)\). This is exact, including both endpoints, because the total stencil degree is \(D_j\).

For residues \(r\bmod 2D\) put \(n_{j,r}=|\{i\in I:i\equiv r,\ e_j(i)=1\}|\). If a bank may be chosen separately on each \(2D\)-phase but cannot change along that phase, **the least possible number of wrong signs is**
\[
 H_{\rm bank}=\sum_{r\bmod 2D}\min_j n_{j,r}.
\]
Pick an attaining bank independently on each phase. Each bank is periodic modulo \(2D\), so their phasewise splice really is one template of period \(2D\); the choices on other phases cannot affect its errors here. Timewise switching could give a smaller number but is not a periodic template.

Thus any Hamming lower bound for period-\(2D\) templates is simultaneously a lower bound for \(H_{\rm bank}\), no matter how many banks are included or how the twists were chosen. In the [suffix-robust power band](./gilbreath_prime_sign_hamming_distance_from_periodic_templates_20261214.md) from rank \(a\le CD\) through rank \(\lfloor(2D)^A\rfloor\), the result is \(H_{\rm bank}\gg (2D)^{A\beta-\eta}\) with the same hypotheses as that theorem. There is **no factor for the number of banks**. The band can be chosen with \(A>1\) arbitrarily close to one and left edge at most \(D\), yielding a lower bound \(\gg D^{\beta-\epsilon}\) on the number of phases where every bank makes some error (each phase holds at most \(\lceil M/(2D)\rceil\) positions).

For the purely spatial companion, let \(B_j\) be the mixed output phases and \(F_j=B_j-\operatorname{supp}C_j\bmod D_j\). Lift each \(F_j\) to residues modulo \(D\). With majority twists, all phase costs vanish off the lifted footprint of that bank. Consequently only their **intersection** can contribute. This spatial intersection alone does not give a new dispersion exponent: when the common-delay filter \(1+S^D\) is itself in the bank, its mixed phases are contained in each lifted footprint, since the common-delay difference is the geometric sum of the smaller-delay differences. The gain is in the time costs inside the common phases, prior to replacing each cost by a worst-case column length.

## Prime-prefix replay

For \(D=256\), use dyadic filters \(Q=(1+S)^q\) at
\[
 (D_j,q)=(256,256),(256,128),(256,192),(256,224),(128,128),(64,32).
\]
On the first 768 odd prime signs, their individual mismatch counts are \(186,203,207,209,291,372\). The exact phasewise splice needs **131** edits; the unconstrained best period-512 template needs 122. At 1,024 signs the best single bank takes 315 edits versus **257** for the splice (unconstrained optimum 251). At 2,048 signs the comparison is 848 versus **666** (optimum 628). The unconstrained optimum counts the minority sign on each \(2D\)-phase. All reads concern parity, not the integer apex or the last-black toll.

The atlas's weighted wall edit card motivates counting actual XOR influence rather than cardinality alone; the relative-clock card motivates permitting a different bank at each phase but maintaining one clock; and the mixed-rail card supplies the support-only limit of the same construction.

~~~js
function splice(M=768,D=256){const flags=new Uint8Array(200000);for(let p=2;p*p<flags.length;p++)if(!flags[p])for(let k=p*p;k<flags.length;k+=p)flags[k]=1;const x=[];for(let p=3;p<flags.length&&x.length<M;p+=2)if(!flags[p])x.push((p%4-1)/2);
const jobs=[[D,D],[D,D-128],[D,D-64],[D,D-32],[D/2,D/2],[D/4,D/4-32]], out=[];
const inds=m=>Array.from({length:m+1},(_,k)=>k).filter(k=>(k&m)===k), E=[];
for(const [d,q] of jobs){const C=inds(d-q),Q=inds(q), ct=Array.from({length:d},()=>[0,0]);for(let i=0;i+q<M;i++){let bit=0;for(const j of Q)bit^=x[i+j];ct[i%d][bit]++;}
const twist=ct.map((_,r)=>C.reduce((a,j)=>{const [v,w]=ct[(r+j)%d];return a^(w>v?1:0)},0));
const e=Array(2*D).fill(0), ch=Array(2*d).fill(0);for(let i=0;i<M;i++){const base=x[i%d]^((Math.floor(i/d)&1)*twist[i%d]);e[i%(2*D)]+=x[i]^base;ch[i%(2*d)]|=1<<x[i];}
E.push(e);out.push(e.reduce((a,b)=>a+b,0));}
const splice=E[0].map((_,r)=>Math.min(...E.map(e=>e[r]))).reduce((a,b)=>a+b,0);
const exact=Array.from({length:2*D},(_,r)=>{let a=0,b=0;for(let i=r;i<M;i+=2*D){a++;b+=x[i];}return Math.min(b,a-b);}).reduce((a,b)=>a+b,0);
return {M,D,out,splice,exact};}
for(const n of [768,1024,2048]) console.log(splice(n));
~~~

# Dyadic Gilbreath packet charge as a sliding register

The [arbitrary-trace charge](https://github.com/eliottcassidy2000/math/blob/daaa2d99a368eb231ad957e83c991892716be142/research/gilbreath-all-boundary-traces-low-charge-packets.md) lets us select rare inexpensive binary packets, but it gives the cost at one marked cut. The [two-boundary atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/1a1b51a52ad370574e8705386062e029b10d3af0/abstract-concepts/gilbreath-two-boundary-trace-pascal-and-integral-carry.md) shows why arbitrarily placing the cut at the edge of the hot region is not an integer certificate. There is a different move: start at a verified binary cut and move it *deeper* before choosing the packet. All deeper cuts remain binary and their charges can be calculated by a sliding window.

## Exact update

Let A_t[j] be the entry at depth j of the right-edge half-gap row after t appends. At any fixed j strictly before the original terminal cell the exact recurrence is A_t[j+1]=|A_t[j]−A_(t−1)[j]|, t≥1. If A_0 is binary from depth m onward and the genuine incoming integers A_t[m] are binary throughout, all relevant deeper entries stay binary. Fix dyadic T and set
```
C_j(z) = sum for 1 ≤ t ≤ T of A_t[j] z^(t−1);
U_j(z) = C_j(1+z).
```
The preceding integer recurrence within the binary region gives, in F₂[z],
```
C_(j+1)(z) = (1+z) C_j(z) + A_0[j] + A_T[j] z^T.
```
Substitute 1+z and reduce mod z^T. Since (1+z)^T=1+z^T,
```
U_(j+1)(z) = z U_j(z) + (A_0[j] XOR A_T[j])   (mod z^T).
```
Thus stepping the cut removes the top impulse bit (which is A_T[j], since the substitution is monic) and appends exactly the initial/final disagreement at j. The terminal trace and its charge are unchanged. Weight changes by 0 when A_0[j]=0 and by 1−2A_T[j] when A_0[j]=1. After T shifts, the left charge is simply the Hamming distance between the two actual rows on the T depths immediately before the new cut. Hence scanning D shifts uses one transformed left trace at the guard, one terminal trace, and the initial and final row entries along the scanned belt; the charged registers can be updated with constant work per depth. In contrast, the replay below explicitly records all intermediate traces to audit the formula.

## Actual consecutive primes up to 200,000

Start at each eligible prefix of edge length L≥2W, cut at depth L−W, and use the next eight genuine appends. Choose one fixed cut per packet, at depth L−W+d, with d bounded by the indicated shift cap. A positive shift reduces the initial suffix width by d. Every tested start had binary integer incoming carries at the original cut, so all the deeper alternatives were valid; these are not parity-only selections.

```
initial W    starts    charge ≤2 at some shift d
                         d=0     d≤8      d≤32
    64        17847       41     150       404
   256        17463       31     120       368
   512        16951       29     133       350
```

The shift cap eight keeps at least 56, 248, or 504 of the original suffix cells. For example, the prefix ending at 4,583 and initial width 256 drops from charge five to two at shift 14. The candidate cuts are nested and the starts overlap. This is a selection improvement for a shorter certified suffix, not free deletion of the belt from the full prime triangle, not a guarantee that the same cut works for successive packets, and not an estimate for infinite supply. Large gaps, uniform parity/divisibility runs, and Gilbreath's conjecture remain open.

## Exact replay

```js
function scan(N=200000,T=8,D=32){
 const q=new Uint8Array(N+1),P=[];
 for(let p=2;p<=N;p++)if(!q[p]){P.push(p);for(let d=p*p;d<=N;d+=p)q[d]=1;}
 const A=new Int32Array(P.length),Ws=[64,256,512],R=Ws.map(W=>({W,pending:[],n:0,valid:0,low:[0,0,0],strict:[0,0],maxGain:0,first:null}));
 const M=(1<<T)-1;const pop=new Uint8Array(M+1);
 for(let i=1;i<=M;i++)pop[i]=pop[i>>1]+(i&1);
 function tr(x){for(let b=1;b<T;b*=2){let mask=0;for(let j=0;j<T;j++)if(!(j&b))mask|=1<<j;x^=(x>>b)&mask;}return x;}
 let L=0;
 for(let i=2;i<P.length;i++){
   let x=(P[i]-P[i-1])/2,hot=-1;
   for(let j=0;j<L;j++){const o=A[j];A[j]=x;if(x>1)hot=j;x=Math.abs(x-o);}
   if(x>1)throw Error('apex');A[L++]=x;
   for(const row of R){
     for(const z of row.pending){
       if(A[z.m]>1)z.bad=true;
       if(z.bad)continue;
       const k=1<<z.age;
       z.r|=x*k;
       // The full arrays are used only to cross-check the sliding algorithm.
       for(let d=0;d<=D;d++){if(A[z.m+d]>1)throw Error('hot suffix');z.c[d]|=k*A[z.m+d];}
       if(++z.age<T)continue;
       row.valid++;
       const r=pop[tr(z.r)],base=r+pop[tr(z.c[0])];let word=tr(z.c[0]),best=base,best8=base,first=0;
       for(let d=1;d<=D;d++){
         word=((word<<1)&M)|(z.init[d-1]^A[z.m+d-1]);
         if(word!==tr(z.c[d]))throw Error('window');
         const cost=r+pop[word];
         if(d<=8)best8=Math.min(cost,best8);
         if(cost<best){best=cost;first=d;}
       }
       row.low[0]+=base<=2;row.low[1]+=best8<=2;row.low[2]+=best<=2;
       row.strict[0]+=best8<base;row.strict[1]+=best<base;
       row.maxGain=Math.max(row.maxGain,base-best);
       if(!row.first&&base>2&&best<=2)row.first={p:P[i-T],base,best,shift:first,r,left:z.c[0]};
     }
     row.pending=row.pending.filter(x=>!x.bad&&x.age<T);
     if(L<2*row.W||i+T>=P.length)continue;
     const m=L-row.W;if(hot>=m)throw Error('not binary');
     row.n++;row.pending.push({m,age:0,r:0,c:new Uint16Array(D+1),init:A.slice(m,m+D),bad:false});
   }
 }
 return R.map(({pending,...z})=>z);
}
const result=scan();
const counts=result.map(x=>x.low);
if(JSON.stringify(counts)!==JSON.stringify([[41,150,404],[31,120,368],[29,133,350]]))throw Error(JSON.stringify(result));
console.log(result);
```

# Whole-test erasure cutoff staircase on the original coarse Gilbreath tape

### Waiting from row 119 to 120 cuts the largest wheel prime by a factor of 408

On the original 262,144-gap tape and standard bands/parities, with zero exact gap reads and one whole wheel prime allowed to go missing, the optimal largest prime for a common row is:

| Target row | Smallest largest prime |
|---|---:|
| 0–49 | Impossible |
| 50–51 | 1,197,221 |
| 52–58 | 1,191,109 |
| 59 | 1,191,089 |
| 60–63 | 1,176,277 |
| 64–65 | 1,155,709 |
| 66–84 | 1,093,249 |
| 85–119 | 1,039,169 |
| 120–127 | 2,549 |
| 128–133 | 1,223 |
| 134 | At most 809 |

- Eliott’s [exact-seed request](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1797797411285129) remains the motivation. The [prior cutoff result](https://github.com/eliottcassidy2000/math/commit/7b7ead6e27e8de51cd6cbc05b5446fd6cbec4831) established row 110 and row 85 separately; this fills the curve. Recent [two-million-tape reliability work](https://github.com/eliottcassidy2000/math/commit/4da21bdb854706ef40599fdcb1b0b0ee241d52f6) loses an added prime with ten baseline tests intact. Here even the smallest baseline prime may disappear.
- **Why the cutoff reaches 1,223 at row 128, not below.** Swap at indices 224658–224659 moves 3,117,431 to 3,117,427 = 1,223 × 2,549 and dies at row 128. Swap 224668–224669 moves 3,117,503 to 3,117,507 = 3 × 1,039,169 and dies at row 120. Together they die only at row 134. Their four distinct rejecting primes have second smallest 1,223. Thus a full panel with largest prime between 3 and 1,222 loses this witness when 3 is omitted. At row 128 the joint tape changes six cells, including 0→2 at 224629. Testing swaps in isolation misses this obstruction.
- **Why no cutoff can certify rows before 50.** Indices 54856–54857 shift 677,333 to 677,329 = 823² and first agree at 50. The single prime 823 is the only possible rejection, so its loss lets the tape through even when all other primes are tested. 
- **Complete upper bounds.** Start at cutoff 809. For each of the 139 odd primes q through 809, tag each odd candidate position by whether it has zero, one, or at least two distinct factors through 809. In the one-factor case retain the factor’s name. Allow zero, or one named q. Enumerate all linked primitive excursions and joint choices using the [one-sided live-frontier proof](https://github.com/eliottcassidy2000/math/blob/dedc6b432106886b5cd396e678736d968ec0ecdb/research/erdos-gilbreath-row110-zero-queries-all-wheel-excursions.md). There are no open displacements; summed over erasures there are 251,676 primitives and 357,912 nonempty group selections. For each selection first agreeing at t, compute the second smallest distinct rejecting prime across *all* its moved composites, infinity if there is none. It contributes that threshold to every row before t. Why sufficient: for a larger cutoff every remaining path is present in at least one baseline erased graph, and its separate groups cannot interact. Every bad group selection on its own is also a tape, so every maximizing threshold above 809 proves necessity. This leaves row 134 as an upper bound rather than an exact cutoff. No panel cardinalities are claimed.

Independent direct replay recomputed the entire absolute-difference rows after each of the four critical edits. The first agreement depths for the first swap, second swap, their union, and the square witness are respectively 128,120,134,50. The joint witness changes exactly six cells at row 128, including 0→2 at 224629. Below is the complete linked local replay for the upper bounds and remaining plateau witnesses.

```js
function run(){
const N=262144,D=134,F=new Uint32Array(5200000),P=[];
for(let p=2;p<F.length;p++)if(!F[p]){if(P.length<N+2)P.push(p); for(let j=p*p;j<F.length;j+=p)if(!F[j])F[j]=p;}
const raw=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2), flip=x=>x<3?0:(((x-3)&2)?-2:2);
const R=[raw]; for(let t=1;t<=D;t++) R.push(R.at(-1).slice(1).map((v,i)=>Math.abs(v-R.at(-1)[i])));
function factors(v){let o=[];while(v>1){let q=F[v]||v;o.push(q);while(v%q===0)v/=q;}return o;}


const U=3+raw.reduce((s,x)=>s+2*(x+Math.max(0,flip(x))),0);
let cutoff=800;while(F[cutoff])cutoff++; if(U>=F.length)throw Error(U);
const owner=new Int32Array(U+1);
for(let z=3;z<=U;z+=2){if(!F[z])continue;let w=z,q=0;while(w>1){const p=F[w]||w;if(p>cutoff)break;if(q){q=-1;break;}q=p;while(w%p===0)w/=p;}owner[z]=q;}
function check(q0){
 let active=[],pieces=[],maxActive=0;
 for(let i=0;i<N;i++){
   const next=[],v=P[i+2],s=flip(raw[i])/2;
   function allowed(H){const z=v+4*H;return z>=3&&(owner[z]===0||owner[z]===q0);}
   for(const [H,ed] of active){
     if(allowed(H))next.push([H,ed]);
     if(s){const k=H+s;if(!k)pieces.push([...ed,i]);else if(allowed(k))next.push([k,[...ed,i]]);}
   }
   if(s&&allowed(s))next.push([s,[i]]);active=next;
   maxActive=Math.max(maxActive,active.length);
 }
 if(active.length)return {active:active.slice(0,10),maxActive,closed:pieces.length};
 pieces.sort((a,b)=>a[0]-b[0]||a.at(-1)-b.at(-1));let tot=0,groups=0,maxopts=0,life=0,memo=null,best=Array(D+1).fill(cutoff),w=Array(D+1).fill(null);
 function mark(ed,t){
 let h=0,lo=Infinity,hi=Infinity,z=0;const s=new Set(ed);
 for(let i=ed[0];i<=ed.at(-1);i++){if(s.has(i))h+=2*flip(raw[i]);if(h){const v=P[i+2]+h;if(!F[v])continue;
  for(const p of factors(v)){if(p<lo){hi=lo;lo=p;z=i;}else if(p>lo&&p<hi){hi=p;z=i;}}
 }}
 for(let d=0;d<t;d++)if(hi>best[d]){best[d]=hi;w[d]=[ed,t,z];}
 }
 function f(ed){
   let a=ed[0],b=ed.at(-1),rmax=b+2;const x=new Uint8Array(D+b-a+2), y=x.slice();
   x.set(raw.subarray(a,b+1));for(const i of ed)x[i-a]+=flip(raw[i]);
   for(let t=1;t<=D;t++){
     const L=Math.max(0,a-1),U=Math.min(b,N-t-1);let l=U+1,r=L-1;const A=R[t-1],B=R[t];
     for(let j=L;j<=U;j++){const z=Math.abs((j>=a?x[j-a]:A[j])-(j<b?x[j+1-a]:A[j+1]));y[j-L]=z;
       if(z!==B[j]){l=Math.min(l,j);r=j;if(j===0&&z>1)return ["wall",t,z];}}
     if(r<l){if(t>life){life=t;memo=ed;} mark(ed,t);return rmax;}
     rmax=Math.max(rmax,r+t+2);x.set(y.subarray(l-L,r-L+1));a=l;b=r;
   }
   mark(ed,D+1);if(D+1>life){life=D+1;memo=ed;}return rmax;
 }
 for(let k=0;k<pieces.length;){let bar=pieces[k][0]+1,opts=[[]],j=k;
   for(;j<pieces.length&&pieces[j][0]<bar;j++){
    const q=pieces[j],n=opts.length;
    for(let r=0;r<n;r++){let v=opts[r];if(v.length&&v.at(-1)>=q[0])continue;
     const ed=v.concat(q),z=f(ed);if(typeof z!=="number")return {ed,z,closed:pieces.length,maxActive};opts.push(ed);bar=Math.max(bar,z);
    }
   }
   k=j;tot+=opts.length-1;groups++;maxopts=Math.max(maxopts,opts.length);
 }
 return {U,closed:pieces.length,tot,groups,maxopts,life,maxActive,memo,best,w};
}
if(P.at(-1)!==3681151||R.some(a=>a[0]>1))throw Error("ref");const o={cutoff,U};
for(const q of P){if(q===2)continue;if(q>cutoff)break;
o[q]=check(q);}
return o;
}
const o=run();
const rows=Object.values(o).filter(x=>x?.best);
if(rows.length!==139||rows.reduce((s,v)=>s+v.tot,0)!==357912)throw Error("replay");
const g=Array.from({length:135},(_,d)=>Math.max(...rows.map(v=>v.best[d])));
console.log(g.flatMap((m,d)=>d===0||m!==g[d-1]?[[d,m]]:[]));
```

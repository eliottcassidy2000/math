# Leave 36,100 raw magnitudes unread and recover exactly the same row 110

Start with the [34,286 collision-free certificate](https://github.com/eliottcassidy2000/math/blob/07f9d2eb9eacf5b6d4d2854e905abcda0081a709/research/gilbreath-row110-coarse-collision-free-34286-certificate.md) on the first 262,144 half-gaps. Keep its exact solitary discrepancy intervals, extinction conditions and compatibility rule; change only the choice of omitted positions.

A rejected candidate whose only incompatible selected mark is k can replace k. If two such candidates are compatible with each other, replace k by both. Recompute their blockers immediately before the swap; earlier swaps may invalidate the original candidate list. Every step preserves pairwise compatibility and increases the mask size. Check for free additions between passes. This is a local improvement of one proven mask, not a global optimum or a need to recompute all triangle completions.

In the exact replay there are 1,806 swaps in the first pass, then two additions and six swaps, then neither. The upgraded mask leaves **36,100 genuinely two-choice raw magnitudes unread**, plus 49,779 fixed by color, so only 176,265 need an exact magnitude. All solitary changes die by row 105. Every completion gives the **identical row 110**, the restored reference uses the lower band endpoint at each omitted site, and row 128 remains binary. The anchored left edge agrees as well. No exact magnitudes at omitted positions are used by verification; selecting the mask itself is offline. The result holds for the recorded prefix through prime 3,681,151, not for all later prefixes.

## Replay

The verification at the end rechecks the entire enlarged mask on the lower-endpoint reference, including all nearby pairwise separations. The all-toggle agreement is a cross-check, not the argument for all completions.

```js
console.log((()=>{const N=262144,D=110;
const S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),p=[];for(let i=2;i<S.length&&p.length<N+2;i++)if(!S[i]){p.push(i);for(let k=i*i;k<S.length;k+=i)S[k]=1;}
const R=[Uint16Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2)];
for(let t=1;t<=D;t++){let z=R[t-1];R.push(Uint16Array.from({length:z.length-1},(_,i)=>Math.abs(z[i]-z[i+1])));}
const seed=R[D],lane=seed.some((x,i)=>!(i&1)&&x>1)?1:0;
if(R.some(x=>x[0]>1)||seed.some((x,i)=>x>((i&1)===lane?1:2)))throw Error("baseline");
const by=Array.from({length:D+2},()=>[]),blocked=new Uint8Array(N),saved=[];
const low=new Uint8Array(N*D),high=new Uint8Array(N*D),life=new Uint8Array(N), chosen=new Uint8Array(N); let v=new Uint16Array(D+2),w=v.slice(),coarse=0,candidates=0,rejected=0,hist={};
function check(j,b){let L=j,U=j;v[0]=b;
 if(j===0&&b>1)return -1;
 for(let t=0;t<D;t++){low[j*D+t]=j-L;high[j*D+t]=j-U;
  const z=R[t],q=R[t+1], A=Math.max(0,L-1),B=Math.min(U,q.length-1);
 let lo=B+1,hi=A-1;
 for(let i=A;i<=B;i++){let a=i>=L&&i<=U?v[i-L]:z[i],b=i+1>=L&&i+1<=U?v[i+1-L]:z[i+1],y=Math.abs(a-b);w[i-A]=y;
  if((i===0&&y>1)||(t+1===D&&y>((i&1)===lane?1:2)))return -1;
  if(y!==q[i]){lo=Math.min(lo,i);hi=i;}}
 if(lo>hi)return t+1;
 for(let i=lo;i<=hi;i++)v[i-lo]=w[i-A];L=lo;U=hi;
 }
 return D+1;
}
for(let j=0;j<N;j++){
 const x=R[0][j];if(x<3){coarse++;continue;}
 const lo=3+4*Math.floor((x-3)/4)+((x-3)&1),z=(x===lo?x+2:x-2),t=check(j,z);
 if(t<0){rejected++;continue;}candidates++;life[j]=t;by[t].push(j);hist[t]=(hist[t]??0)+1;
}
function sep(j,k){if(j>k)[j,k]=[k,j];const n=Math.min(life[j],life[k]);if(k-j>n)return true;
 for(let t=0;t<n;t++)if(k-low[k*D+t]-(j-high[j*D+t])<2)return false;return true;}
 for(let t=1;t<=D;t++)for(const j of by[t]){let good=true;for(let k=Math.max(0,j-t);k<=Math.min(N-1,j+t);k++)if(chosen[k]&&!sep(j,k)){good=false;break;}if(good){saved.push([j,t]);chosen[j]=1;}}

function blockers(j,limit=2){
 let out=[];
 for(let k=Math.max(0,j-life[j]);k<=Math.min(N-1,j+life[j]);k++)
   if(chosen[k]&&k!==j&&!sep(j,k)){out.push(k);if(out.length>=limit)break;}
 return out;
}
let orig=saved.length,stats=[];
for(let pass=0;pass<4;pass++){
 let bins=new Map(),add=0,swap=0;
 for(let j=0;j<N;j++)if(life[j]&&life[j]<=D&&!chosen[j]){
  let b=blockers(j);
  if(!b.length){chosen[j]=1;add++}
  if(b.length===1){if(!bins.has(b[0]))bins.set(b[0],[]);bins.get(b[0]).push(j);}
 }
 for(let [k,B] of bins){if(!chosen[k]||B.length<2)continue;
  let alive=B.filter(j=>!chosen[j]&&String(blockers(j))===String([k]));let found=false;
  for(let i=0;i<alive.length&&!found;i++)for(let h=i+1;h<alive.length;h++)
   if(sep(alive[i],alive[h])){
    chosen[k]=0;chosen[alive[i]]=chosen[alive[h]]=1;swap++;found=true;break;
   }
 }
 stats.push([add,swap]);if(!add&&!swap)break;
}
saved.length=0;for(let j=0;j<N;j++)if(chosen[j])saved.push([j,life[j]]);
if(orig!==34286||saved.length!==36100||String(stats)!=="0,1806,2,6,0,0")throw Error([orig,saved.length,stats]);
 // independently replay the completion toggling every selected mark
 let alt=R[0].slice();
 for(const [j] of saved){const x=alt[j],lo=3+4*Math.floor((x-3)/4)+((x-3)&1);alt[j]=(x===lo?x+2:x-2);}
 for(let t=1;t<=D;t++){let y=new Uint16Array(alt.length-1);for(let i=0;i<y.length;i++)y[i]=Math.abs(alt[i]-alt[i+1]);alt=y;if(alt[0]!==R[t][0])throw Error("wall");}
 if(alt.some((x,i)=>x!==seed[i]))throw Error("seed");
 // Verification reference: use the lower color endpoint at each unmarked raw site.
 const nom=R[0].slice();for(const [j] of saved){const x=nom[j];nom[j]=3+4*Math.floor((x-3)/4)+((x-3)&1);}
 R[0]=nom;
 for(let t=1;t<=D;t++){const z=R[t-1],q=new Uint16Array(z.length-1);for(let i=0;i<q.length;i++)q[i]=Math.abs(z[i]-z[i+1]);R[t]=q;}
 if(R.some(x=>x[0]>1)||R[D].some((x,i)=>x!==seed[i]))throw Error("nominal reference");
 for(const [j,t] of saved){const tau=check(j,R[0][j]+2);if(tau!==t)throw Error(["verifier tau",j,t,tau]);}
 const order=saved.slice().sort((a,b)=>a[0]-b[0]);
 for(let i=0;i<order.length;i++)for(let j=i+1;j<order.length&&order[j][0]-order[i][0]<=D;j++)if(!sep(order[i][0],order[j][0]))throw Error("verifier separation");
 let capLane=R[D].slice();for(let t=D;t<128;t++){const q=new Uint16Array(capLane.length-1);for(let i=0;i<q.length;i++)q[i]=Math.abs(capLane[i]-capLane[i+1]);capLane=q;if(q[0]>1)throw Error("wall to reset");}
 if(capLane.some(x=>x>1))throw Error("binary row 128");
 return {orig,stats,N,prime:p.at(-1),D,lane,coarse,candidates,rejected,saved:saved.length,exact:N-coarse-saved.length,maxLifetime:Math.max(...saved.map(v=>v[1])),row128:true,firstOmitted:order.slice(0,12).map(v=>v[0])};
})());

```

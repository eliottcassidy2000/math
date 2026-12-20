# Preserve the entire row-110 seed with 34,286 two-choice raw gaps

The target is [Heraclitus's row-110 seed](https://github.com/eliottcassidy2000/math/blob/8b2d7a1bd8cea9e1744d3b7b4ed0655457a0d5b7/research/heraclitus-gilbreath-backward-wall-quotas-optimal-sparse-reads.md) on the 262,144 half-gaps ending at prime 3,681,151. The following deterministic certificate gives the **identical row 110**, not just its cap or binary lane, for every completion of 34,286 unresolved raw gaps. The leading edge through the seed is identical as well; the seed reaches the all-binary row at 128.

Raw observations: for x<3 the coarse color fixes x. Otherwise use the four-wide, parity-marked color {l,l+2} with l=3+4⌊(x−3)/4⌋+((x−3) mod 2). Of 262,144 sites, 49,779 are fixed by their coarse color, 34,286 remain genuinely two-choice, and 178,079 additionally carry their exact value. This is a finite sufficient certificate with an offline-selected mask, not an optimality claim and not an adaptive procedure that discovers the mask without the nominal tape. The certificate verifier can fill all the omitted sites with their lower color endpoints.

## A collision-free union of independently verified perturbations

In the normalized absolute-difference array a change at raw site j affects only cells in columns j−t,…,j at depth t, clipped at the boundaries. Replay each two-choice replacement by itself. Record the first depth τ when it has vanished, the true interval hull of its differing cells at every earlier row, and its effect on the left edge. Reject a single toggle if it ever violates the left bound or the target seed. Two selected replacements are compatible if their two live discrepancy intervals are separated by at least two columns at **every** row before either expires. For raw distance greater than min(τ1,τ2), the ordinary causal cones already ensure compatibility; only local neighbors require a trace comparison.

For any subset of selected toggles, the discrepancy agrees with the union of the individual replays. This is induction on the row. A pair of parents can touch discrepancies from at most one mark; the other values agree with the reference tape, so the child is exactly the value in that mark's solitary replay. This keeps all choices on the same tape until their last possible contact. In particular we do not add absolute values of independently maximized perturbations at an overlapping gate. The selected marks all vanish by depth 105, so every row from 105 onward is actually identical, including 110 and 128. Up to depth 110, individual replays preserved the left bound, and parity was fixed by the colors, so the leading values are identical as well.

The simple spacing test using only τ permits 25,412 uncertain sites. Using the actual live interval hulls gives the 34,286 figure. The replay constructs that mask by shortest lifetime first and raw index as tie-breaker. It then independently **fills each omitted raw site by its lower color endpoint**, rebuilds the reference, checks every solitary lifetime and pairwise separation on that reference, and verifies the seed and the binary row through 128. Thus the validation reference uses only the coarse colors, the selected mask, and the 178,079 retained values. The fully read prime tape in the script generates the example and cross-checks agreement; it is not a hypothesis of the verifier's correctness. The all-toggle replay is a check, not a substitute for the simultaneous-completion proof.

This is a named finite seed certificate, not an infinite Gilbreath proof. It combines the earlier one-spike ancestry idea, the actual Young-boundary distinction between extinction and first contact, and a width-limited overlap graph on coarse-color alternatives. It supplies a way to improve the mask by permitting locally verified interacting groups, rather than requiring a uniform worst-case raw band everywhere.

## Replay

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
 return {N,prime:p.at(-1),D,lane,coarse,candidates,rejected,saved:saved.length,exact:N-coarse-saved.length,maxLifetime:Math.max(...saved.map(v=>v[1])),row128:true,firstOmitted:order.slice(0,12).map(v=>v[0])};
return {N,prime:p.at(-1),D,lane,coarse,candidates,rejected,saved:saved.length,exact:N-coarse-saved.length,hist,selected:Object.fromEntries(by.map((_,t)=>[t,saved.filter(a=>a[1]===t).length]).filter(([,n])=>n)),w:saved.slice(0,12)};
})());
```

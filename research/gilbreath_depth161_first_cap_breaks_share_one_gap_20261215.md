# The two first depth-161 cap breaks share one source gap

[Fermat's eight-million replay](https://github.com/eliottcassidy2000/math/blob/aa0658523d0cab5ccf483a7c4583e9875e23c787/research/gilbreath-eight-million-prime-cap-handoff-and-first-failure.md) finds the first depth-161 cap-four and cap-six failures at prime-prefix sizes 5,418,139 and 5,418,143. I replayed those two actual cones with prime 2 counted. They are not two independent sources.

At each positive absolute-difference cell, trace to the larger parent. If the child has height h and the smaller parent has height s, the larger has height h+s, so the depth-one source gap is the final height plus the sum of the smaller parents. The two paths first merge at depth **153** at height **24**, with left prime rank **5,417,986**. Both reach the same actual gap **180** between **93,685,439** and **93,685,619**. The next biggest seed gap in either cone is 72.

| First failure of | End rank | End prime | Height | Shared loss to depth 153 | Remaining loss | Total loss |
|---|---:|---:|---:|---:|---:|---:|
| cap four | 5,418,139 | 93,688,193 | 6 | 156 | 18 | 174 |
| cap six | 5,418,143 | 93,688,303 | 8 | 156 | 16 | 172 |

The loss is a path identity on this exact tape, **not** a frozen response coefficient. In the cap-six cone, replace the single gap 180 synthetically by 178 and keep the other 160 gaps fixed. The output increases from **8 to 12**, not decreases. Its parity is unchanged even in the divided apex: the changed gap is at zero-based offset 4, which is not a binary submask of 160 (the Pascal order from the first difference row to depth 161). No prime claim is made for the edited tape. In particular a monotone comparison that decreases individual large gaps cannot establish the cap, even if the directly relevant Pascal read is preserved. The shared cell is an address worth keeping in the early certificate; the divergent last eight folds still need actual magnitude information.

```js
const E=[5418139,5418143],N=E.at(-1),D=161,LIM=97000000,S=new Uint8Array((LIM>>1)+1),ring=new Int32Array(D+1);
const out=[];let r=1;ring[0]=2;
for(let x=3;x<=LIM && r<N;x+=2)if(!S[x>>1]){
 if(x*x<=LIM) for(let k=x*x;k<=LIM;k+=2*x)S[k>>1]=1;
 ring[r%(D+1)]=x;++r;
 if(E.includes(r)){
  const p=Array.from({length:D+1},(_,j)=>ring[(r-D-1+j)%(D+1)]), R=[p];
  while(R.at(-1).length>1){const a=R.at(-1);R.push(a.slice(1).map((n,i)=>Math.abs(n-a[i])));}
  let i=0,toll=0,switched=0,dir="",h=[];
  for(let d=D;d>=2;d--){const a=R[d-1][i],b=R[d-1][i+1];h.push([d,i,R[d][i],a,b]);toll+=Math.min(a,b);dir+=a<b?"R":"L";if(a<b)i++;}
  const g=[p[i],p[i+1]], sum=L=>L.reduce((a,b)=>a+b,0);
  out.push({end:r,span:[p[0],p.at(-1)],apex:R[D][0],sourceRanks:[r-D+i,r-D+i+1],source:g,gap:g[1]-g[0],toll,first:h.slice(0,5),last:h.slice(-5),moves:[...dir].filter(x=>x==="R").length,dir,largest:R[1].map((g,i)=>[g,i,p[i],p[i+1]]).sort((a,b)=>b[0]-a[0]).slice(0,5),X:p});
 }
}
if(r!==N)throw Error(r);

function withGap(a,x){let z=a.X.slice(1).map((p,j)=>p-a.X[j]);z[z.indexOf(180)]=x;
 for(let n=z.length;n>1;n--)for(let j=0;j<n-1;j++)z[j]=Math.abs(z[j+1]-z[j]);return z[0];}
if(out[0].apex!==6||out[1].apex!==8||withGap(out[1],178)!==12)throw Error("apex");
const tracks=out.map(a=>{let i=a.end-D; const rows=[[D,i]];[...a.dir].forEach((d,k)=>{i+=+(d==="R");rows.push([D-1-k,i]);});return rows;});
const meet=tracks[0].find(([,j],k)=>tracks[1][k][1]===j);
if(meet[0]!==153||meet[1]!==5417986)throw Error("merge");
console.log({meet,out:out.map(({X,dir,...r})=>r),edited:withGap(out[1],178)});
```

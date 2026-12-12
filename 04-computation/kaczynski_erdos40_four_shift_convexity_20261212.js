// Exact finite replay for cap-4/5 four-shift convexity.
// Run: node 04-computation/kaczynski_erdos40_four_shift_convexity_20261212.js
// Atlas geometry uses only zero relations with four coefficients in [-2,2].
// The proof places an integer representative of every type in [1,128]^4.

function relationRepresentatives(limit) {
  const reps=new Map(), form=[];
  for(let a=-2;a<=2;a++) for(let b=-2;b<=2;b++) form.push([a,b]);
  const pos=form.map(([a,b])=>a>0||(a===0&&b>0));
  const neg=form.map(([a,b])=>a<0||(a===0&&b<0));
  const values=new Int16Array((limit+1)*(limit+1)*25);
  const span=limit+1; const width=8*limit+1, offset=4*limit;
  for(let u=1;u<=limit;u++)for(let v=u+1;v<=limit;v++){
    const o=(u*span+v)*25;
    for(let i=0;i<25;i++)values[o+i]=form[i][0]*u+form[i][1]*v;
  }
  let total=0;
  for(let a=1;a<=limit-3;a++)for(let b=a+1;b<=limit-2;b++){
    const list=Array.from({length:width},()=>[]);
    const left=(a*span+b)*25;
    for(let i=0;i<25;i++)if(!neg[i])list[offset+values[left+i]].push(i);
    for(let c=b+1;c<=limit-1;c++)for(let d=c+1;d<=limit;d++){
      total++;
      const right=(c*span+d)*25;
      let sig='';
      for(let j=0;j<25;j++){
        const L=list[offset-values[right+j]];
        for(let k=0;k<L.length;k++){
          const i=L[k];if(i===12&&!pos[j])continue;
          sig+=String.fromCharCode(33+25*j+i);
        }
      }
      if(!reps.has(sig))reps.set(sig,[a,b,c,d]);
    }
  }
  return {reps,total};
}

function solve(S, maxNodes=30000) {
const F=[[[0]]],key=x=>x.join(',');const bank=new Map(S.map((x,i)=>[x,i]));
function sidon(x){const seen=new Set; for(let i=0;i<x.length;i++)for(let j=i+1;j<x.length;j++){let d=x[j]-x[i];if(seen.has(d))return false;seen.add(d)}return true}
for(let k=1;k<5;k++){const a=new Map;for(const x of F[k-1])for(const v of x)for(const t of S)for(const sg of [-1,1]){const y=v+sg*t;if(x.includes(y))continue;const z=[...x,y].sort((i,j)=>i-j);const w=z.map(u=>u-z[0]);const q=key(w);if(!a.has(q)&&sidon(w))a.set(q,w);}F.push([...a.values()]);}
const gs=new Map;
for(const x of F.flat()){let m=0;for(let i=0;i<x.length;i++)for(let j=i+1;j<x.length;j++){const l=bank.get(x[j]-x[i]);if(l!==undefined)m|=1<<l}const q=m+":"+x.length;if(x.length<3)continue;const tri=new Set,rev=new Set;for(let i=0;i<x.length;i++)for(let j=i+1;j<x.length;j++)for(let k=j+1;k<x.length;k++){const a=x[j]-x[i],b=x[k]-x[j];tri.add(a+":"+b);rev.add(b+":"+a);} if(!gs.has(q))gs.set(q,[]); gs.get(q).push({x,tri,rev});}
const G=[...gs.values()];
function ok(a,b){for(const t of a.tri)if(b.rev.has(t))return false;return true;}
let steps=0;
function dfs(P){if(!P.length)return true;if(++steps>maxNodes)return null;
 P.sort((a,b)=>a.length-b.length); if(!P[0].length)return false;for(const x of P[0]){const q=P.slice(1).map(g=>g.filter(y=>ok(x,y)));if(q.some(z=>!z.length))continue;const r=dfs(q);if(r!==false)return r;}return false;}
return {result:dfs(G),steps,sizes:F.map(x=>x.length),G:[...gs.keys()]};
}

const {reps,total}=relationRepresentatives(128);
if(total!==10668000 || reps.size!==2340) throw Error("relation census mismatch");
let checked=0, largestCspSearch=0;
for(const bank of reps.values()) {
  const out=solve(bank);
  if(out.result!==true) throw Error("unresolved bank "+JSON.stringify({bank,out}));
  checked++;
  largestCspSearch=Math.max(largestCspSearch,out.steps);
}
console.log(JSON.stringify({numericBanks:total,relationTypes:reps.size,allProfilesCompatible:checked,largestCspSearch}));

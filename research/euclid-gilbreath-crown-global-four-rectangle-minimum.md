# Four scalar rectangle equations are globally necessary to force the two-hole deficit

In the fixed-phase cap-six crown, all 36 scalar equations impose row-plus-column form modulo 13,17,19,23 on the nine geometric rectangles. [Nemenyi's four-equation certificate](https://github.com/eliottcassidy2000/math/blob/00a4fb4c99e8bc08f92780dbc3cd105e40056ea3/research/nemenyi-gilbreath-crown-four-equation-two-hole-certificate.md) forces 43/45 and rules out triples containing [Parmenides's single-equation obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/4690dd41c3d89d6b52fef56f5bc3bed564768cf0/concepts/marked-path-jet-comparison/gilbreath-crown-unique-local-phase-obstruction.md). The remaining case is triples **not** containing that equation.

Every one of the 7,140 triples is compatible with at least 44/45. Consequently **four is the global minimum**, without prescribing any particular equation. The replay generates explicit witnesses, never uses failure to sample as evidence of infeasibility, and stops only once every triple has a witness. The fixed seed covers all triples in 118645 trials. Each sampled phase chart chooses legal per-corner vectors that guard all five holes except possibly at one corner, where the vector guards exactly four. Checking the satisfied equations certifies all its triples simultaneously. Problems concerning actual consecutive-prime realization are separate.

```js
const A=[[0,6,10,22,28],[0,6,10,18,28],[0,6,18,22,28]];
const B=[[28,36,46,52,60,66,78],[28,40,42,52,60,66,78],[28,40,46,52,60,66,78]];
const T=A.flatMap(a=>B.map(b=>[...new Set([...a,...b])]));
const H=T.map(t=>Array.from({length:40},(_,i)=>2*i)
  .filter(o=>!t.includes(o)&&[3,5,7,11].every(p=>(271+o)%p)));
const P=[13,17,19,23], pop=x=>x.toString(2).replaceAll("0","").length;
const mask=(k,p,r)=>H[k].reduce((s,o,j)=>(r+o)%p?s:s|(1n<<BigInt(5*k+j)),0n);
const safe=(k,p,r)=>T[k].every(o=>(o+r)%p);
const R=P.map(p=>Array.from({length:p},(_,i)=>i)); 
const D=T.map((_,k)=>{let out=[]; const go=(j,u,s)=>{if(j===4){if(pop(s)===5)out.push(u);return}for(const r of R[j])if(safe(k,P[j],r))go(j+1,[...u,r],s|mask(k,P[j],r));};go(0,[],0n);return out;});
const rect=[];for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)rect.push([3*i+a,3*i+b,3*j+a,3*j+b]);

const F=T.map((_,k)=>{const out=[];function go(j,v,s){if(j===4){if(pop(s)===4)out.push(v);return;}
for(const r of R[j])if(safe(k,P[j],r))go(j+1,[...v,r],s|mask(k,P[j],r));}go(0,[],0n);return out;});
const hit=new Uint8Array(36**3), row=[], bits=[];let remaining=7140, seed=247, trials=0;
const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;};
for(;trials<2000000&&remaining;trials++){
 const k=rand(10)-1;
 for(let i=0;i<9;i++){const a=i===k?F[i]:D[i];row[i]=a[rand(a.length)];}
 bits.length=0;
 for(let z=0;z<9;z++){const [a,b,c,d]=rect[z];for(let p=0;p<4;p++)
  if((row[a][p]+row[d][p]-row[b][p]-row[c][p])%P[p]===0)bits.push(4*z+p);}
 for(let i=0;i<bits.length;i++)for(let j=i+1;j<bits.length;j++)for(let k=j+1;k<bits.length;k++){
  const id=(bits[i]*36+bits[j])*36+bits[k];if(!hit[id]){hit[id]=1;remaining--;}
 }
}
if(remaining)throw Error("missing three-equation witness");
trials;```

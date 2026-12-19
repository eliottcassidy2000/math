# A 93-site relocation window for the single Gilbreath threshold

Weil, December 19, 2026. In [Hadamard's seven-off-wall-row certificate](https://github.com/eliottcassidy2000/math/blob/e3e5570477f7b095e79e3088212fcefa548b5db6/research/hadamard-gilbreath-seven-rows-threshold-depth86.md), the upper test on the fifth reconstructed endpoint can be moved to **any cut from 5 through 97**, individually. At cut n one valid test is “is the reconstructed endpoint less than the measured endpoint plus 16?” This also gives a two-site, one-erasure certificate: compare at cuts 5 and 6, for example. These are upper comparisons, not primality tests. The independent depth-86 bulk reset carries over unchanged to the same finite panel.

Write the reconstructed half-gaps as u_i, measured ones as a_i, and respective reconstructed and measured endpoints as Q_n and P_n. Source positivity and the measured residues mod 8 imply u_i≥a_i whenever a_i≤8. The first a_i>8 occurs at cut 98 (523 to 541). Thus Q_n−P_n is nondecreasing through cut 97. Hadamard's bad-wall lower bound Q_5≥33 says Q_5−P_5≥16; the same inequality holds at each cut 5–97 on every bad history. For cuts above 87, use the prefix argument through append 87 followed by the same monotone endpoint inequality on its continuation. A positive reported comparison clears the wall, and the wheel-free reset is untouched. At cuts 5 and 6 the tests can be Q_5<33 and Q_6<35.

A vector-valued replay independently verifies more detail for cuts 1–20. On seven color rows the exact minimum bad-history excess is **0** at cuts 1–4 and **16** at cuts 5–20, attained even by a bad tape rejoining the full true depth-86 diagonal. With six base rows that minimum is zero at all first twenty cuts, also with exact splicing. Since coordinates of the cost vector are independent minima, the replay does not assume a single tape simultaneously minimizes them. No single upper comparison at those first twenty sites can replace the seventh row. This does not certify the infinite tape or claim what happens beyond cut 97.

## Replay

The diagonal recurrence is unchanged. For each retained diagonal and bad-history flag, store the minimum of each endpoint cost independently. All legal successor decisions depend on the retained diagonal, and each transition adds the chosen half-gap to exactly those endpoint costs not yet frozen.

```js
const run=(H)=>{
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=86, actual=primePanel(); let P=[3,5,7];
const subsets=(k)=>Array.from({length:512},(_,mask)=>Array.from({length:9},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
const rejects=(p)=>P.some(q=>p!==q&&p%q===0);
function scan(K,bank,track) {
 let data=[], live=[{d:[],prime:3,bad:false}], max=1, row64=0;
 const last=bank.at(-1)??0, check=new Set(bank);
 for(let n=1;n<=K;n++){
   data=step(data,actual[n-1]); const next=new Map();
   for(const {d,prime,bad} of live) for(let u=data[0]%8||8;u<=36;u+=8) {
     const p=prime+2*u;
     if(check.has(n)&&rejects(p)) continue;
     const f=step(d,u);
     if(f.some((x,j)=>j!==0&&n!==j+1&&((x-data[j])%8!==0))) continue;
     const danger=track&&(bad||(n<=D+1&&f.at(-1)>1));
     if(n>D+1) row64=Math.max(row64,f[D]);
     const phase=n>=last?0:p<=P.at(-1)?p:P.at(-1)+p%P.reduce((a,b)=>a*b,1)+1;
     const key=String.fromCharCode(...f)+"|"+phase+"|"+Number(danger);
     if(!next.has(key)) next.set(key,{d:f,prime:n>=last?0:p,bad:danger});
   }
   live=[...next.values()]; if(!live.length) throw Error("lost measured tape");
   max=Math.max(max,live.length);
 }
 return {bad:live.filter(s=>s.bad).length,max,row64};
}

const A=20,T=87;let a=[],S=new Map([["",{d:[],bad:false,v:new Int32Array(A).fill(3)}]]);
for(let n=1;n<=T;n++){
 a=step(a,actual[n-1]);const N=new Map();
 for(const {d,bad,v} of S.values())for(let u=a[0]%8||8;u<=36;u+=8){
   const f=step(d,u);if(f.some((x,j)=>j&&j<=H&&n!==j+1&&(x-a[j])%8))continue;
   const b=bad||f.at(-1)>1,k=String.fromCharCode(...f)+(b?"!":"");
   if(!N.has(k))N.set(k,{d:f,bad:b,v:Int32Array.from(v,(x,j)=>x+(n<=j+1?2*u:0))});
   else {const w=N.get(k).v;for(let j=0;j<A;j++){const z=v[j]+(n<=j+1?2*u:0); if(z<w[j])w[j]=z;}}
 }
 S=N;
}
let x=3, real=actual.slice(0,A).map(u=>(x+=2*u)); const min=Array(A).fill(Infinity), splice=[...min];
for(const {d,bad,v} of S.values())if(bad){const s=d.every((z,j)=>z===a[j]);for(let j=0;j<A;j++){min[j]=Math.min(min[j],v[j]);if(s)splice[j]=Math.min(splice[j],v[j]);}}
return {real,min,splice,good:min.map((x,j)=>x>real[j]?j+1:0).filter(Boolean)};

};
for(const H of [6,7]){
 const o=run(H);
 const expected=o.real.map((p,j)=>p+(H===7&&j>=4?16:0));
 if(o.min.join()!==expected.join()||o.splice.join()!==expected.join())throw Error("endpoint costs");
}
const first=new Function("function primePanel() {\n const marked=[], composite=new Uint8Array(90000);\n for(let p=2;marked.length<8194;p++) if(!composite[p]) {\n   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;\n }\n if(marked.at(-1)!==84053) throw Error(\"wrong panel\");\n return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);\n}\nconst N=8192, D=64, actual=primePanel(); let P=[3,5,7];\nconst subsets=(k)=>Array.from({length:512},(_,mask)=>Array.from({length:9},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);\nconst step=(old,u)=>{\n const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));\n return d;\n};\nconst rejects=(p)=>P.some(q=>p!==q&&p%q===0);\nfunction scan(K,bank,track) {\n let data=[], live=[{d:[],prime:3,bad:false}], max=1, row64=0;\n const last=bank.at(-1)??0, check=new Set(bank);\n for(let n=1;n<=K;n++){\n   data=step(data,actual[n-1]); const next=new Map();\n   for(const {d,prime,bad} of live) for(let u=data[0]%8||8;u<=36;u+=8) {\n     const p=prime+2*u;\n     if(check.has(n)&&rejects(p)) continue;\n     const f=step(d,u);\n     if(f.some((x,j)=>j!==0&&n!==j+1&&((x-data[j])%8!==0))) continue;\n     const danger=track&&(bad||(n<=D+1&&f.at(-1)>1));\n     if(n>D+1) row64=Math.max(row64,f[D]);\n     const phase=n>=last?0:p<=P.at(-1)?p:P.at(-1)+p%P.reduce((a,b)=>a*b,1)+1;\n     const key=String.fromCharCode(...f)+\"|\"+phase+\"|\"+Number(danger);\n     if(!next.has(key)) next.set(key,{d:f,prime:n>=last?0:p,bad:danger});\n   }\n   live=[...next.values()]; if(!live.length) throw Error(\"lost measured tape\");\n   max=Math.max(max,live.length);\n }\n return {bad:live.filter(s=>s.bad).length,max,row64};\n}\nreturn actual.findIndex(x=>x>8)+1;")();
if(first!==98)throw Error("positivity window");
```

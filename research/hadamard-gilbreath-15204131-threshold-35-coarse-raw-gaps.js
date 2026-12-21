// Local repair at 15,204,131 from coarse older raw half-gaps.
// The 35 chosen old half-gaps are known only by parity and width-four band.
// The entering half-gap 77 and the other 60 old half-gaps are exact.
// Check each group's variants separately. Two groups cannot share an output
// gate: their changed sites at each same row are separated by at least two.
// Induction gives exact superposition, so the right-edge mass is at most
// 53+10=63 for all 2^35 joint choices, and the new depth-95 height is >=14.
// This supplies the single >=8 comparison, not the other parts of the
// certificate or a prime-adjacency guarantee for the synthetic variants.
const tape=[9,15,15,1,2,1,17,15,4,8,12,16,2,6,1,3,3,15,3,2,12,16,5,9,12,1,5,7,2,24,19,11,15,7,2,25,3,15,3,9,2,3,1,2,15,4,8,1,5,1,3,2,9,9,3,3,4,12,9,15,11,4,20,4,3,2,7,8,1,12,18,2,7,6,2,13,17,4,8,13,2,1,2,4,20,6,9,1,9,5,10,6,2,3,7];
const groups=[[53,54,55,56,57],[29,30,31,32,33],[5,6,7,8,9],[66,67,68,69,70],[93,94],[86,87,88,89],[41,42],[44,45,46,47],[81],[36],[14]];
function local(P,W=151){
const L=P-10000,N=P+500,s=new Uint8Array(N-L+1);for(let i=2;i*i<=N;i++)for(let j=Math.max(i*i,Math.ceil(L/i)*i);j<=N;j+=i)s[j-L]=1;
const p=[];for(let i=L;i<=N;i++)if(!s[i-L])p.push(i);
const t=p.indexOf(P);if(t<W)throw Error("small sample");
const a=p.slice(t-W,t+1).slice(1).map((x,j)=>(x-p[t-W+j])/2);
function edge(a){let e=[];for(let y of a){for(let k=0;k<e.length;k++){let d=e[k];e[k]=y;y=Math.abs(y-d);}e.push(y)}return e;}
return {a,d:edge(a.slice(0,-1)),e:edge(a),nx:(p[t+1]-P)/2};
}

const mark=local(15204131);
if(mark.a.at(-1)!==77||String(mark.a.slice(-96,-1))!==String(tape))throw Error("wrong prime data");
function tri(a){let b=[a.slice()];while(b.at(-1).length>1)b.push(b.at(-1).slice(0,-1).map((x,i)=>Math.abs(x-b.at(-1)[i+1])));return b;}
const base=tri(tape),mass=B=>B.reduce((s,r)=>s+r.at(-1),0),m0=mass(base);
const variants=groups.map(I=>{
 const sup=base.map(()=>new Set());let extra=0;
 for(let m=1;m<1<<I.length;m++){
  const a=tape.slice();I.forEach((j,k)=>{if(m>>k&1)a[j]^=2;});if(a.some(v=>v<1))throw Error("bad raw half-gap");
  const b=tri(a);extra=Math.max(extra,mass(b)-m0);
  b.forEach((r,k)=>r.forEach((x,j)=>{if(x!==base[k][j])sup[k].add(j);}));
 }
 return {sup,extra};
});
variants.forEach(({sup},i)=>variants.slice(0,i).forEach(({sup:q})=>
 sup.forEach((row,k)=>{for(const j of row)if(q[k].has(j-1)||q[k].has(j)||q[k].has(j+1))throw Error("overlap");})));
const hidden=new Set(groups.flat()).size,upper=m0+variants.reduce((s,r)=>s+r.extra,0);
if(hidden!==35||m0!==53||upper!==63)throw Error("incorrect budget");
console.log({hidden,exactOld:tape.length-hidden,base:m0,upper,minDepth95:77-upper});

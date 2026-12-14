
const P=274177, L=64, J=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026], held=new Set(J);
function pow(a,n,p){let r=1;while(n){if(n%2)r=r*a%p;a=a*a%p;n=Math.floor(n/2);}return r;}
const S=new Uint8Array(P);for(let i=0;i<P;i++)S[i*i%P]=1;
const M=Array.from({length:L},(_,i)=>{
 const n=8+i,a=pow(2,pow(2,n-1,128),P),C=pow(2,2*n+3,P),F=(a*a+1)%P,R=new Uint8Array(P);
 for(let k=0,x=(a+1)%P;k<P;k++,x=(x+C)%P)R[k]=S[(x*x%P-F+P)%P];
 return R;
});
function charge(k,g=4){let one=0,inside=0;
 for(let j=0;j<64;j+=g){let count=0;for(let i=j;i<j+g;i++)count+=M[i][k];
 one+=count;inside+=count*(g-count);}
 return one*(64-one)-inside;
}

const groups=[
 [16,34,29],
 [19,14,30,48,4,59,21,27,45],
 [30,59,48,21,55,14,44,4,19,27,42,36,33],
 [48,42,14,30,4,45,33,55,3,19,59,27,21,36,9]
];
function data(g){
 const distinct=new Set(g.map(i=>i>>2));
 if(distinct.size!==g.length)throw Error("not a quotient transversal");
 let D=0;for(const k of J){const a=g.reduce((n,i)=>n+M[i][k],0);D+=a*(g.length-a);}
 return [g.length,D];
}
const rows=groups.map(data);
if(String(rows)!=="3,4,9,136,13,340,15,490")throw Error("representatives");
function LB(s,k,D){const q=Math.floor(k*k/4);return Math.ceil(((2*s+2)*k*(k-1)/2-q-D)/q);}
const sample=[2,9,12,20,50,100,200,500,1000];
function scan(g,extra,mixed){
 const T=64*(64-g)/2,base=J.reduce((a,k)=>a+charge(k,g),0)+extra,H=new Uint32Array(1025);
 for(let k=0;k<P;k++)if(!held.has(k))H[charge(k,g)]++;
 if(g===4&&(H[994]!==96||H.slice(995).some(Boolean)||base!==11572+extra))throw Error("capacity");
 function need(s){
   let r=T*(2*s+2)-1024-base,m=0;
   for(let j=1024;j&&r>0;j--){
     if(mixed&&j===960)return m+Math.ceil(r/960);
     const x=Math.min(H[j],Math.ceil(r/j));m+=x;r-=j*x;
   }
   return r>0?Infinity:m;
 }
 return sample.map(need);
}
const physQ=scan(4,0,false),pubMix=scan(4,5040,true),full=scan(1,0,false);
const cut=sample.map(s=>Math.max(...rows.map(([k,D])=>LB(s,k,D))));
const table=sample.map((s,i)=>[s,Math.max(cut[i],physQ[i]),pubMix[i],Math.max(cut[i],full[i])]);
if(String(table)!=="2,6,0,6,9,29,21,29,12,40,33,40,20,69,64,70,50,185,180,188,100,379,374,385,200,767,762,779,500,1935,1929,1960,1000,3885,3880,3929")throw Error(JSON.stringify(table));
console.log(table);

const addition=[164214,41295,141915,3402,204067,252973,256070,124847,184143,210902,251730,150912,15326,54766,265250,19403,265844,199232,211387,110,169081,129056,123773,272771,13400,52936,225486,158275,197238,9766,126378,215651,237439,228355,55157,161866,247623,233950,150036,199466,106688,230431,243426,79821,153615,50174,268671,131466,107097,167212,259324,211236,216324,266746,111749,258136,9072,226280,269240,66475,123388,200341,29827,232000,56956,159260,152921,209552,65951,15910,115677,37144,228287,172511,61341,265873,194769,2069,11948,192748,115964,113080,128754];
if(new Set([...J,...addition]).size!==J.length+addition.length)throw Error("slot repetition");
for(const [length,target] of [[38,19],[50,25],[83,41]]){
 let min=1000;
 const W=[...J,...addition.slice(0,length)];
 for(let i=0;i<64;i++)for(let j=0;j<i;j++){
   const d=W.reduce((a,k)=>a+(M[i][k]^M[j][k]),0); min=Math.min(min,d);
 }
 if(min<target)throw Error(JSON.stringify({length,min,target}));
 console.log({length,min});
}

const tighter=[[19,[164214,41295,141915,204067,252973,256070,124847,184143,210902,251730,150912,15326,54766,265250,19403,265844,199232,211387,110,169081,129056,123773,272771,13400,52936,225486,158275,197238,9766,126378,215651,237439,228355,55157,161866,247623,5224]],[25,[164214,41295,141915,3402,204067,252973,256070,124847,184143,210902,251730,150912,15326,54766,265250,19403,265844,199232,211387,110,169081,123773,272771,13400,52936,225486,158275,197238,9766,126378,215651,237439,228355,55157,161866,247623,233950,150036,199466,106688,243426,79821,153615,50174,268671,131466,107097,167212,239066]],[41,[164214,41295,141915,3402,204067,252973,256070,124847,184143,210902,251730,150912,15326,54766,265250,19403,265844,199232,211387,110,169081,129056,123773,272771,13400,52936,225486,197238,9766,126378,215651,237439,228355,55157,161866,247623,233950,150036,199466,106688,230431,243426,79821,153615,50174,268671,131466,107097,259324,211236,216324,266746,111749,258136,9072,226280,269240,66475,123388,200341,29827,232000,56956,159260,152921,209552,65951,15910,115677,37144,228287,172511,61341,265873,194769,2069,11948,192748,115964,113080,128754,167212]]];
if(String(tighter.map(([,b])=>b.length))!=="37,49,82")throw Error("new lengths");
for(const [target,B] of tighter){
 const a=[...J,...B];
 if(new Set(a).size!==a.length)throw Error("not distinct");
 let d=Infinity;for(let i=0;i<64;i++)for(let j=0;j<i;j++)d=Math.min(d,a.reduce((s,k)=>s+(M[i][k]^M[j][k]),0));
 if(d<target)throw Error("invalid tighter witness");
 console.log({target,d,added:B.length});
}

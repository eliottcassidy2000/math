function primeRow(){
 const p=191913031,L=p-30000,H=p+30000,c=new Uint8Array(H-L+1);
 for(let q=2;q*q<=H;q++){let prime=true;for(let d=2;d*d<=q;d++)if(q%d===0){prime=false;break}if(!prime)continue;for(let j=Math.ceil(L/q)*q;j<=H;j+=q)c[j-L]=1}
 const P=[];for(let x=L;x<=H;x++)if(!c[x-L])P.push(x);
 const k=P.indexOf(p);if(k<200)throw Error('anchor');
 const depth=172,lo=40,hi=108;
 let row=P.slice(k+lo-depth,k+hi+1);
 for(let t=0;t<depth;t++)row=row.slice(1).map((v,i)=>Math.abs(v-row[i]));
 return {row,lo};
}
function apex(x){while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0]}
function bank(A,B,C,E){const S=Array.from({length:16},(_,z)=>A*(z&1)-B*(z>>1&1)-C*(z>>2&1)-E*(z>>3&1)), L=S.map((_,z)=>2*(z>>3)+ +((z&7)===0));const F=new Set();for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)if(L[i]!==L[j])F.add(Math.abs(S[i]-S[j]));return F;}
function census(M){let high=0,best,eligible=0,capHist={};for(let A=1;A<=M;A++)for(let B=1;B<=M;B++)for(let C=1;C<=M;C++)for(let E=1;E<=M;E++){const f=bank(A,B,C,E);if(f.has(0))continue;eligible++;const caps=[];for(let w=1;w<=M;w++){let m=Math.min(...[...f].filter(x=>x%w===0)); caps.push(m/w-1);}const t=caps.reduce((a,b)=>a+b,0);if(t>high){high=t;best=[A,B,C,E,caps,[...f].sort((a,b)=>a-b)];}capHist[t]=(capHist[t]||0)+1;}return {M,high,best,eligible,capHist}}
const ok=(v,m)=>{if(!v)throw Error(m)};
const summaries=Array.from({length:8},(_,i)=>census(i+1));
ok(summaries[6].high===1&&summaries[6].eligible===180,"ceiling seven census");
const {row,lo}=primeRow();
const main=row.slice(0,26), I=main.flatMap((x,i)=>x===0||x===4?[i+lo]:[]).concat([95,98,108]);
const live=[44,48,50,98], nuisance=I.filter(p=>p>=44&&p<=98&&!live.includes(p));
ok(I.length===16&&nuisance.length===11&&live.map(p=>row[p-lo]).join()==="0,4,4,4","fixture");
const list=[];
for(let A=1;A<=8;A++)for(let B=1;B<=8;B++)for(let C=1;C<=8;C++)for(let E=1;E<=8;E++){
 const F=bank(A,B,C,E);if(F.has(0))continue;
 const caps=Array.from({length:8},(_,i)=>Math.min(...[...F].filter(x=>!(x%(i+1))))/(i+1)-1);
 if(Number.isFinite(caps[7])){ok(caps.reduce((a,b)=>a+b,0)<=4,"finite cap");continue}
 ok(caps.slice(0,-1).every(k=>k===0),"only eights");
 const score=Array.from({length:16},(_,z)=>A*(z&1)-B*(z>>1&1)-C*(z>>2&1)-E*(z>>3&1));
 const alpha=new Set(score.flatMap(x=>Array.from({length:nuisance.length+1},(_,j)=>x+8*j))).size;
 ok(alpha===100,"alphabet");list.push([A,B,C,E]);
}
ok(list.length===12,"twelve read types");
const answers=new Map();
for(let m=0;m<2**I.length;m++){
 const x=row.slice();I.forEach((p,i)=>{if(m>>i&1)x[p-lo]=4-x[p-lo]});
 const flip=p=>+(x[p-lo]!==row[p-lo]);
 const label=+!(flip(44)||flip(48)||flip(50))+2*flip(98);
 let y=x.slice(0,26), hot=false;
 for(let d=0;d<=24;d++){if(d>=18&&y.some(v=>v>4))hot=true;y=y.slice(1).map((v,i)=>Math.abs(v-y[i]));}
 const c=x[98-lo], descent1=Math.abs(c-x[97-lo]), descent2=Math.abs(descent1-Math.abs(x[97-lo]-x[96-lo]));
 ok(+hot+2*+(descent1>4)===label&&descent1===descent2,"joint labels");
 const score=x[44-lo]+7*x[48-lo]+7*x[50-lo]+4*x[98-lo]+nuisance.reduce((s,p)=>s+8*x[p-lo],0);
 if(answers.has(score))ok(answers.get(score)===label,"collision");
 answers.set(score,label);
}
ok(answers.size===100,"empirical alphabet");
console.log(JSON.stringify({completions:2**I.length,nuisance,eligible:summaries.map(x=>x.eligible),weights:list,answers:answers.size}));

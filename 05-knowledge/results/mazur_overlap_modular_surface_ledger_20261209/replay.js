"use strict";
const rows=[
 ["1",0,6/5,1],["C2",1,2,2],["C3",0,3,3],["C4",1,4,4],["C5",0,6,5],
 ["C6",1,6,6],["C7",0,12,7],["C8",1,12,8],["C9",0,18,9],["C10",1,18,10],
 ["C12",1,24,12],["D2",2,3,4],["D4",2,6,8],["D6",2,12,12],["D8",2,24,16]
].map(([T,r,d,n])=>({T,r,d,n,band:1+Math.floor(24/d),sign:n%2?"u":n%4?"s":"x",k3:d<=12}));
function bins(keys){let m=new Map();for(const x of rows){const k=keys.map(a=>x[a]).join(":");if(!m.has(k))m.set(k,[]);m.get(k).push(x.T);}return [...m.values()];}
const ok=(v,s)=>{if(!v)throw Error(s)};
ok(bins(["d","r"]).length===15,"exact profile");
ok(JSON.stringify(bins(["band","r"]).filter(a=>a.length>1))==='[["C10","C12"]]','unique old collision');
ok(bins(["band","r","sign"]).length===15,"exact three-view split");
ok(bins(["sign"]).map(a=>a.length).join()==="5,3,7","signed split");
const p=new Set(["01","12","23","34","04"]), k=(i,j)=>[i,j].sort().join("");let routes=[];
for(let x=2;x<=5;x++)for(let y=2;y<=5;y++)for(let z=2;z<=5;z++){
 if(new Set([x,y,z]).size!==3)continue;
 const e=[k(0,x),k(x,y),k(y,z),k(z,1)];
 if(e.every(v=>!p.has(v)))routes.push([x,y,z].join(""));
}
ok(routes.length===5,"five odd pentagon shapes");
const mu=(d,e)=>{let v=e*e;for(let p=2;p<=e;p++){if(e%p||Array.from({length:p-2},(_,j)=>j+2).some(j=>p%j===0))continue;v*=1-1/(p*p);}return Math.round(v)*(d===2?2:1)};
for(const x of rows.filter(o=>o.d>=6)){
 const d=x.T.startsWith("D")?2:1, e=x.n/d;
 ok(mu(d,e)===4*x.d,"modular index "+x.T);
}
console.log({oddPaths:routes,markedLabellings:routes.length*2**5,minimalReading:["band","r","sign"]});

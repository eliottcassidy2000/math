const r=(()=>{
let laws=0,shifts=0,overlaps=0;
for(let C=5;C<=48;C++)for(let seed=1;seed<=12;seed++){
 const v=Array.from({length:C+1},(_,e)=>e===seed%(C+1)&&C>=8?0:1+((e*e+seed*e+3*seed)%7));
 const W=v.reduce((s,x)=>s+x,0),M=v.reduce((s,x,i)=>s+i*x,0),G=Math.max(...v);
 const Q=Array.from({length:C+2},(_,x)=>v.slice(x).reduce((a,b)=>a+b,0));
 const a=Q.slice(0,C+1).map((x,i)=>i?x+Q[i+1]:Q[1]);
 if(a.reduce((s,x)=>s+x,0)!==2*M)throw Error('normalizer');
 const pt=Array.from({length:C+1},()=>Array(C+1).fill(0));
 for(let x=0;x<=C;x++)for(let e=0;e<=C;e++)pt[x][Math.abs(x-e)]+=v[e];
 for(let y=0;y<=C;y++)if(pt.reduce((s,row,x)=>s+row[y]*a[x],0)!==W*a[y])throw Error('stationarity');
 const H=d=>a.reduce((s,x,i)=>s+x*(v[i+d]??0),0);
 if(H(0)!==W*Q[1])throw Error('hazard');
 for(let d=-4;d<=4;d++){if(Math.abs(H(d)-H(0))>4*W*G*Math.abs(d))throw Error('shift');shifts++;}
 const holes=v.filter(x=>x===0).length;
 for(let x=0;x<=C;x++)for(let y=x;y<=C;y++){
  const s=pt[x].reduce((u,z,j)=>u+Math.min(z,pt[y][j]),0);
  if(s<Math.floor(C/2)+1-2*holes)throw Error('mixing');overlaps++;
 }
 laws++;
}
return {laws,shifts,overlaps};
})();
if(r.laws!==528||r.shifts!==4752||r.overlaps!==249480)throw Error("incomplete replay");
console.log(r);

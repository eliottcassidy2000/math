const r=(()=>{
const A=[[2,2,3],[3,2,2],[2,3,2]],D=[[7],[3,7],[1,3,7]];
const uniq=a=>[...new Set(a)].sort((x,y)=>x-y);
const inv=(E,ys)=>E.slice().reverse().reduce((a,e)=>uniq(a.flatMap(y=>y<=e?[e+y,e-y]:[e+y])),ys);
let schedules=0,levels=0,branches=0;
for(let s=2;s<=100;s++)for(let y=0;y<s;y++)for(let i=0;i<3;i++){
 const e=A[i].map(v=>v*s),pred=uniq(D[i].flatMap(d=>[d*s-y,d*s+y]));
 if(inv(e,[y]).join()!==pred.join())throw Error('block');branches++;
}
for(let n=1;n<=5;n++)for(let id=0;id<3**n;id++){
 let x=id,k=Array.from({length:n},()=>{const i=x%3;x=Math.floor(x/3);return i;});
 const E=k.flatMap((i,j)=>A[i].map(v=>v*8**(n-1-j)));
 let Z=[0];
 for(let j=n-1;j>=0;j--){const s=8**(n-1-j);Z=uniq(Z.flatMap(y=>D[k[j]].flatMap(d=>[d*s-y,d*s+y])));}
 if(inv(E,[0]).join()!==Z.join()|| Z.length!==k.reduce((a,i)=>a*2*D[i].length,1)/2)throw Error('zeros');
 // Apply each signed map to the integer grid at target depth n.
 let grid=[[0,1]];
 for(let j=n-1;j>=0;j--){ const s=8**(n-1-j);
   grid=grid.flatMap(([a,b])=>D[k[j]].flatMap(d=>[[d*s+a,d*s+b],[d*s-b,d*s-a]]));
   const u=new Set(grid.map(([a,b])=>a));
   if(u.size!==grid.length||grid.some(([a,b])=>a<0||b!==a+1))throw Error('overlap');
   levels++;
 }
 schedules++;
}
return {schedules,levels,branches};
})();
if(r.schedules!==363||r.levels!==1641||r.branches!==15147)throw Error("incomplete replay");
console.log(r);

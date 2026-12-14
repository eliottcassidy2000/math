for(let r=4;r<=40;r++){
 const b=r-2,z=[...Array(r).keys()],A=[[7,7],[11,11],[12,13],[13,12]];
 function e(i,x,j,y){
  if(i>j)return e(j,y,i,x);
  if(x>=4||y>=4)return x!==y;
  return i===0?(A[x][j-1]>>y&1)!==0:(31710>>(4*x+y)&1)!==0;
 }
 let E=0,U=0;for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)
 for(const x of z)for(const y of z)if(e(i,x,j,y)){
  const p=z.filter(w=>e(i,x,3-i-j,w)&&e(j,y,3-i-j,w)).length;
  if(p!==b&&p!==b-1)throw Error("pages");E++;U+=p===b-1;
 }
 if(E!==3*r*(r-1)-2||U!==4*r-8)throw Error("counts");
 const opts=x=>z.filter(y=>!e(0,x,1,y)&&!e(0,x,2,y)).join(",");
 if(opts(2)!=="1"||opts(3)!=="1"||!z.every(x=>z.every(y=>e(1,x,2,y)===(x!==y))))throw Error("Hall");
 if(r>=5)for(let d=0;d<=r;d++)for(let x=1;x<=r;x++)for(let y=1;y<=r;y++){
  if(x*y-b*Math.min(x,y)>d)continue;
  if(x+y>2*r-2||(x+y===2*r-2&&(x!==r-1||y!==r-1||d<r-1))||(d<=1&&x+y>=2*r-3))throw Error("rectangle");
 }
}
console.log("37 caps checked.");

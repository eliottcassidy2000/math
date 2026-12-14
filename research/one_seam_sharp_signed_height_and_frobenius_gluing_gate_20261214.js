const b=[[1,0],[0,1],[-1,-1]],out=[];
for(let K=1;K<=10;K++){
 const m=2**K,R=new Set();
 function see(k,x,y){if(k>K){R.add((x%m+m)%m+m*((y%m+m)%m));return}
  for(const [a,c] of b){const w=2**Math.max(1,k-1);see(k+1,x+w*a,y+w*c);}}
 see(1,1,0);if(R.size!==(3**K-1)/2)throw Error("unsigned count");
 out.push([K,R.size,4**(K-1)]);
}
for(let K=2;K<=8;K++)for(let x=1;x<2**K;x+=2)for(let y=0;y<2**K;y+=2){
 let a=1,c=0;
 for(let i=2;i<=K;i++){
  const w=2**(i-1),u=((x-a)/w)&1,v=((y-c)/w)&1;
  if(u||v){const j=v?(u?2:1):0;a+=w*b[j][0];c+=w*b[j][1];}
  if((a-x)%(2*w)||(c-y)%(2*w))throw Error("signed correction");
 }
}
console.log(out);
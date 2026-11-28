function pathCount(v,mask){
 const word=(2*v).toString(2), n=word.length;
 const edge=Array.from({length:6},()=>Array(6).fill(false));
 let k=0;
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
   edge[i][j]=!(mask>>k++&1);edge[j][i]=!edge[i][j];
 }
 const rows=Array.from({length:64},()=>[]);
 for(let S=0;S<64;S++){
   function visit(T,first,last){
     if(T===S){rows[S].push([first,last]);return}
     for(let i=0;i<6;i++)if((S>>i&1)&&!(T>>i&1)&&(last<0||edge[last][i]))
       visit(T|1<<i,first<0?i:first,i);
   }
   visit(0,-1,-1);
 }
 const good=[1,1,0,0,1,0,1,0], g=Array.from({length:2},()=>Array(2).fill(0));
 for(let S=0;S<256;S++){
   const T=255^S;
   for(const [first,last] of rows[S&63])for(const [f,l] of rows[T&63]){
     const end = S&128?7:S&64?6:last;
     const begin = f>=0?f:T&64?6:T&128?7:-1;
     for(let leftOK=0;leftOK<2;leftOK++)
     for(let rightEmpty=0;rightEmpty<2;rightEmpty++)
       if((end<0?leftOK:!good[end])&&(!rightEmpty||begin<0||good[begin]))g[leftOK][rightEmpty]++;
   }
 }
 // Count prefix ownership by first post-apex index j and last pre-apex i.
 const ok=i=>+(i<0||word[i]==="0");
 let total=g[ok(n-1)][1]; // every prefix vertex is pre-apex
 for(let j=0;j<n;j++)if(word[j]==="1"){
   total+=g[ok(j-1)][0]; // no pre-apex vertex occurs after j
   for(let i=j+1;i<n;i++) total+=2**(i-j-1)*g[ok(i)][0];
 }
 return total;
}
const rows=[[3023,22472899,36853302999],[4748,87340623,142761535249]];
function F(x){return (x**3-x)/6;}
for(const [c,v,L] of rows){
 const low=[c-1,c-5,c-5,c+13,5],hi=[c+2,c+6,c+6,c-12,15];
 const H=a=>1+2*a.reduce((u,x)=>u+F(x),0);
 if(!(v.toString(2).startsWith("1010")&&Math.min(...low,...hi)>=2&&H(low)===L&&H(hi)===L+2&&pathCount(v,177)===L&&pathCount(v,181)===L+2))throw Error("literal bridge");
 console.log({c,L,n:(2*v).toString(2).length+9});
}

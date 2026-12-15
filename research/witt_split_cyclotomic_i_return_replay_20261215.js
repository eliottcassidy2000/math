// node witt_split_cyclotomic_i_return_replay.js
const add=([a,b],[c,d])=>[a+c,b+d];
const neg=([a,b])=>[-a,-b];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const sub=(a,b)=>add(a,neg(b));
const qm=([A,B],[C,D])=>{
  const bd=mul(B,D); // omega^2=-omega-1
  return [sub(mul(A,C),bd),sub(add(mul(A,D),mul(B,C)),bd)];
};
const div=(z,k)=>{
  let [a,b]=z;
  for(let j=0;j<k;j++){
    if((a+b)%2) return false;
    [a,b]=[(a+b)/2,(b-a)/2];
  }
  return true;
};
let X=[[0,0]], d=[1,0], counts=[];
for(let k=1;k<=5;k++){
  X=X.concat(X.map(x=>add(x,d)));
  d=mul(d,[1,1]);
  let n=0;
  for(const A of X) for(const B of X){
    const x=[A,B], s=qm(x,x), [U,V]=qm(s,s);
    const N=add(sub(mul(A,A),mul(A,B)),mul(B,B));
    n+=+(div(sub(U,[1,0]),k)&&div(V,k)&&div(sub(N,[0,1]),k));
  }
  counts.push(n);
}
if(counts.join()!=="1,2,4,8,0") throw Error(counts);
console.log(counts);

function masks(q,fn){function go(i,last,first,a){if(i===q){fn(a);return}go(i+1,false,first,a);if(!last&&!(i===q-1&&first))go(i+1,true,first||i===0,a.concat(i))}go(0,false,false,[])}
function stat(q,r,a){let p=Array.from({length:q},(_,i)=>i);for(let i of a)[p[i],p[(i+1)%q]]=[p[(i+1)%q],p[i]];let seen=[],cs=[];for(let i=0;i<q;i++)if(!seen[i]){let j=i,l=0,w=0;do{seen[j]=1;l++;const d=(p[j]-j+q+1)%q-1;w+=r+d;j=(j+r+d)%q}while(i!==j);cs.push([w/q,l])}return cs}
function choices(q,r,B){let a=[];for(let w=1;w<=r;w++)for(let l=Math.ceil(w*q/(r+B));l<=Math.floor(w*q/(r-B))&&l<=q;l++)a.push([w,l]);return a}
function bound(q,r,B){let L=choices(q,r,B),D=Array.from({length:r+1},()=>Array(q+1).fill(-Infinity));D[0][0]=0;for(let w=1;w<=r;w++)for(let l=1;l<=q;l++)for(let [a,b] of L)if(a<=w&&b<=l)D[w][l]=Math.max(D[w][l],D[w-a][l-b]+1);return D[r][q]}
function formula(q,r,B){
 if(3*r<=q||2*r===q||(2*(r+B)>=q&&3*(r-B)<=q))return r;
 if(2*(r+B)<q)return q-2*r;
 if(5*(r-B)<=2*q)return 3*r-q;
 return 5*r-2*q;
}
let checks=0, branches=[0,0,0,0];
for(let q=3;q<=42;q++)for(let r=2;r<=q/2;r++)for(let B=Math.ceil(q/12);B<r;B++){
  const c=formula(q,r,B),want=bound(q,r,B);if(c!==want)throw Error([q,r,B,c,want]);
  if(c===r)branches[0]++;else if(c===q-2*r)branches[1]++;else if(c===3*r-q)branches[2]++;else branches[3]++;
  checks++;
}
console.log(checks,branches);

for(const [q,r,B] of [[84,41,7],[120,59,10],[156,77,13]]) {
 const c=formula(q,r,B), want=bound(q,r,B);
 if(c!==want||c!==5*r-2*q)throw Error([q,r,B,c,want]);
 console.log(q,r,B,c);
}

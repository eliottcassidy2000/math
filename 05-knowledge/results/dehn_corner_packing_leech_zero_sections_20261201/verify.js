const assert=x=>{if(!x)throw Error("assertion failed")};
const pop=x=>{let k=0;while(x){x&=x-1;k++}return k};
const g=[0,1,5,6,7,9,11].reduce((s,i)=>s|(1<<i),0);
const blocks=[];
for(let u=0;u<4096;u++){
 let x=0;
 for(let i=0;i<12;i++)if(u>>i&1)x^=g<<i;
 x|=(pop(x)&1)<<23;
 if(pop(x)===8)blocks.push(x);
}
assert(blocks.length===759);
const stats=[];
for(let t=0;t<=5;t++){
 const F=blocks.filter(x=>!(x&((1<<t)-1)));
 const I=Array.from({length:24-t},(_,j)=>F.filter(x=>x>>(j+t)&1).length);
 const h={}; for(const i of I)h[i]=(h[i]||0)+1;
 stats.push([t,F.length,h]);
}
assert(JSON.stringify(stats)==='[[0,759,{"253":24}],[1,506,{"176":23}],[2,330,{"120":22}],[3,210,{"80":21}],[4,130,{"52":20}],[5,78,{"32":3,"33":16}]]');
for(const [a,b,c] of [[3,4,5],[15,112,113]]){
 assert(a*a+b*b===c*c && a*a*b%6===0);
 const A=a*a,B=b*b;
 assert(4*A!==A+2*B&&2*A!==A+2*B&&4*A!==3*(A+2*B));
}
const corners=[0,1,2,3,4,5,6,7];
let largest=0;
for(let s=0;s<256;s++){
 const v=corners.filter(x=>s>>x&1);
 if(v.every((x,i)=>v.slice(i+1).every(y=>pop(x^y)>=2)))largest=Math.max(largest,v.length);
}
assert(largest===4);
assert(4*759*128/24===16192);
assert(4*(4*253+506*128)/23===11440);
console.log(stats);
console.log("Verified corner packing cap, Leech octad incidence, and both Pythagorean witnesses.");
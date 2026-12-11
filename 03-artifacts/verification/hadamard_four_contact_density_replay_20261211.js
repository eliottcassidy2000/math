const assert=require('node:assert/strict');
const base=[[3,5,6,8,9],[0,4,5,6,8,9],[0,1,3,6],[1,4],
[0,2,5,6,7,8,9],[2,3,6],[3],[0,1,2,3,5,6],[2,3,5,6,7,9],[7,5,2,6,3]];
const old=[9,7,5,2,6], extras=[[],[0,1],[8],[0,1,8]];
function arc(u,v,word){
  if(u<10&&v<10)return base[u].includes(v)&&!(u===1&&v===0);
  if(u>=10&&v>=10)return u<v;
  if(u<10)return !arc(v,u,word);
  return [3,...old,...extras[word[u-10]]].includes(v);
}
function check(word){
  const legal=/^[AB]*$|^B[BD]*[AB]*$|^C[CD]*[AB]*$/;
  const letters='ABCD';
  let disjoint=0;
  for(let k=0;k<1<<word.length;k++){
    const X=word.filter((_,i)=>(k>>i)&1),Y=word.filter((_,i)=>!((k>>i)&1));
    disjoint+=Number((!X.length||([0,2].includes(X[0])&&X.at(-1)>=2))&&(!Y.length||Y[0]<2));
  }
  const good=legal.test(word.map(i=>letters[i]).join(''));
  assert.equal(disjoint===1,good);
  if(!good||word.length<3)return;
  const isB=word[0]===1,gated=isB?3:1;
  const fixed=isB?[[7],[9,2],[],[],[],[5,6]]:[[7],[2],[],[],[],[9,5,6]];
  const gates=[gated,0,5],landmarks=[0,1,8,3,4];
  const ways=3**(word.length-3);
  for(let c=0;c<ways;c++){
    const gaps=[[],[],[],[],[],[]];
    for(let j=0;j<word.length;j++){
      gaps[gates[j<3?j:Math.floor(c/3**(j-3))%3]].push(10+j);
    }
    const path=gaps.flatMap((a,i)=>a.concat(fixed[i],i<5?[landmarks[i]]:[]));
    assert.equal(new Set(path).size,10+word.length);
    assert(path.slice(1).every((v,i)=>arc(path[i],v,word)));
  }
}
for(let L=0;L<=7;L++)for(let c=0;c<4**L;c++)
  check(Array.from({length:L},(_,j)=>(c>>(2*j))&3));
const repeats={2:[2,0,3,1,4,8,9,7,5,10,6],5:[2,0,5,3,1,4,8,9,7,10,6],
 6:[2,0,5,6,3,1,4,8,9,7,10],7:[2,0,3,4,7,1,8,9,10,5,6],
 9:[2,0,3,4,8,9,7,1,10,5,6]};
for(const [v,a] of Object.entries(repeats)){
  assert.equal(a[0],2);assert.equal(new Set(a).size,11);
  const b=a.map(j=>j===10?Number(v):j);
  assert(b.slice(1).every((y,i)=>arc(b[i],y,[])));
}
console.log('All four-contact words through length seven and five repeat witnesses checked.');
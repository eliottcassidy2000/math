
function gcd(a,b){return b?gcd(b,a%b):a}
function orbitIds(d){
 const ids=new Int32Array(d).fill(-1),reps=[];
 for(let a=1;a<d;a++)if(ids[a]<0&&gcd(a,d)===1){
  let x=a;do{ids[x]=reps.length;x=(2*x)%d}while(x!==a);
  reps.push(a);
 }
 return [ids,reps];
}
function order(d){let x=2%d,n=1;while(x!==1){x=(2*x)%d;n++}return n}
function test(max){
 const positive=[];let n=0,hard=0,primeD=0,mixedD=0;
 for(let d=3;d<=max;d+=2){
  const h=order(d);if(h%2===0)continue;
  const [I,reps]=orbitIds(d);if(reps.length%3)continue;
  const color=new Int8Array(reps.length).fill(-1);
  for(let a of reps) color[I[(a*a%d)*a%d]]=0;
  const gen=reps.find(a=>color[I[a]]<0);
  for(let a of reps) if(color[I[a]]===0){color[I[a*gen%d]]=1;color[I[(a*gen%d)*gen%d]]=2}
  if(color.some(x=>x<0)) {
   // Q can be noncyclic with more than one 3-factor: the full cube
   // subgroup then has index >3. Build a cubic character directly.
   const cube=new Set(reps.filter(a=>color[I[a]]===0).map(a=>I[a]));
   const cols=new Int8Array(reps.length).fill(-1);
   let kernel=[...cube];
   for(let a of reps){if(kernel.length===reps.length/3)break;
    const S=new Set(kernel);
    if(!S.has(I[a]))for(let b of kernel){S.add(I[a*reps[b]%d]);S.add(I[(a*reps[b]%d)*a%d]);}
    kernel=[...S];
   }
   if(kernel.length!==reps.length/3)throw Error("kernel");
   const u=reps.find(a=>!kernel.includes(I[a]));
   for(let b of kernel){const a=reps[b];cols[I[a]]=0;cols[I[a*u%d]]=1;cols[I[(a*u%d)*u%d]]=2}
   color.set(cols);
  }
  let x=2;
  while(x<d-1&&(I[x]<0||I[x+1]<0||color[I[x]]!==1||color[I[x+1]]!==2))x++;
  if(x===d-1)throw Error("no transversal "+d);
  const seen=new Set();
  for(let a of reps) if(color[I[a]]===0){
   for(let z of [a,a*x%d,a*(x+1)%d]){
    if(seen.has(I[z]))throw Error("collision");
    seen.add(I[z]);
   }
  }
  if(seen.size!==reps.length)throw Error("cover");
  const prime=Array.from({length:Math.floor(Math.sqrt(d))-1},(_,k)=>k+2).every(p=>d%p);
  if(h%3===0){hard++;if(prime)primeD++;else mixedD++}
  if([31,127,223,511,3511].includes(d)|| (prime&&h%3===0&&positive.filter(z=>z.prime&&z.h%3===0).length<5))positive.push({d,h,q:reps.length,x,prime});
  n++;
 }
 return {max,n,hard,primeD,mixedD,positive};
}


function check511(){
 const d=511,I=new Int32Array(d).fill(-1),R=[];
 for(let a=1;a<d;a++)if(I[a]<0){
  let x=a;do{I[x]=R.length;x=2*x%d}while(x!==a);
  R.push(a);
 }
 const pack=[[9,64,73],[27,192,219],[77,5,82],[119,504,112],[57,261,318],[17,208,225],[123,120,243],[91,19,110],[75,266,341],[79,268,347],[37,464,501],[87,271,358],[43,70,113],[223,90,313],[51,279,330],[109,106,215],[61,398,459],[117,202,319],[175,302,477]];
 const seen=new Set(), split={};
 for(let [a,b,c] of pack){
  if((a+b)%d!==c)throw Error("Schur relation");
  for(let x of [a,b,c]){
   if(seen.has(I[x]))throw Error("repeated orbit");
   seen.add(I[x]);
  }
 }
 for(let a of R)split[gcd(a,d)]=(split[gcd(a,d)]||0)+1;
 const leftover=R.filter((_,j)=>!seen.has(j));
 if(R.length!==58||seen.size!==57||leftover.length!==1||I[leftover[0]]!==I[255])throw Error("certificate");
 return {split,pack:pack.length,leftover};
}
console.log(JSON.stringify({scan:test(Number(process.argv[2]||10000)),witness:check511()}));

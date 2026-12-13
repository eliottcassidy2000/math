function certify(P=105, N=13){
  const used=new Set([1]),a=[0,1],facts=new Map();
  const prime=x=>{if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true};
  for(let n=2;n<N;n++){
    for(let v=n%2?1:2;;v+=2) {
      if(used.has(v))continue;
      const s=a[n-1]+v, yes=!prime(s); facts.set(s,yes);
      if(yes){a[n]=v;used.add(v);break;}
    }
    if(Math.abs(a[n]-n)>8 || Math.abs(a[n]-a[n-1])>11)throw Error("bad seed");
  }
  for(let v=1;v<N-8;v++)if(!used.has(v))throw Error("old hole in seed");
  let occ=0, pr=0, co=0;
  for(let j=0;j<17;j++){
    if(used.has(N-8+j)) occ|=1<<j;
    const f=facts.get(2*N-17+2*j);
    if(f===true)co|=1<<j;
    if(f===false)pr|=1<<j;
  }
  const seed=[N%P,occ,(a[N-1]-(N-1)+8)/2,pr,co];
  const queue=[seed],seen=new Set([seed.join(",")]); let maxHoles=0,arg=null;
  const gcd=(x,y)=>y?gcd(y,x%y):Math.abs(x);
  for(let p=0;p<queue.length;p++){
    let [n,occ,u,pr,co]=queue[p], mustStop=false;
    for(let j=0;j<9;j++){
      if(occ&(1<<(2*j))) continue;
      const bit=1<<(u+j);
      if(pr&bit) continue;
      const forced=(co&bit)||gcd(2*n-17+2*(u+j),P)>1;
      const filled=occ|(1<<(2*j));
      const holes=Array.from({length:9},(_,i)=>i).filter(i=>!(filled>>i&1)).length;if(holes>maxHoles){maxHoles=holes;arg=[queue[p],j];}if(!(filled&1))return {failure:"old hole", state:queue[p], j};
      if(Math.abs(1+2*(j-u))>11)return {failure:"large jump", state:queue[p], j};
      const next=[(n+1)%P,filled>>1,j,pr>>1,(co|bit)>>1], key=next.join(",");
      if(!seen.has(key)){seen.add(key);queue.push(next);}
      if(forced){mustStop=true;break;}
      pr|=bit;
    }
    if(!mustStop)return {failure:"escaped window",state:queue[p]};
  }
  let reset=0, argReset=null;
  for(const st of queue){
    let m=st[1], t=0;
    // Clean steps choose the least unused value of the required parity.
    while(m!==255){
      let j=0;while(m>>j&1)j+=2;
      m=(m|(1<<j))>>1;t++;
      if(t>16)throw Error("reset failed");
    }
    if(t>reset){reset=t;argReset=st;}
  }
  const seedHoles = Math.max(...a.slice(1).map((_,i)=>i+1-a.slice(1,i+2).filter(v=>v<=i+1).length));
  return {states:queue.length, seed, sharp:[a[5]-5,a[11]-a[10]],maxHoles,arg,reset,argReset,seedHoles};
}
const proof=certify();
if(proof.states!==4826||String(proof.sharp)!=="8,-11"||proof.maxHoles!==4||proof.seedHoles!==4||proof.reset!==8)throw Error(JSON.stringify(proof));
console.log(JSON.stringify(proof));
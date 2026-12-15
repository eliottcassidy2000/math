function price(A,B){
const N=A*B,all=(1<<N)-1,pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const row=Array.from({length:A},(_,i)=>((1<<B)-1)<<(B*i));
const col=Array.from({length:B},(_,j)=>row.reduce((s,_,i)=>s|(1<<(B*i+j)),0));
const axes=[...row,...col];
function done(S){if(S&1)return true;if(pop(S&row[0])>=2||pop(S&col[0])>=2)return true;return pop(S)>=3&&!axes.some(a=>(S&~a)===0);}
const out=[];for(let e=0;e<=N-B-1;e++){
const want=e===0?1:e<=B-2?e+2:e+3;const m=new Map();
function win(U,S,b,d){if(done(S))return true;if(!d||U===all||!done(S|(all^U)))return false;const k=U+","+S+","+b+","+d;if(m.has(k))return m.get(k);let winVal=false;for(let V=all^U;V;V&=V-1){const x=V&-V;if(win(U|x,S|x,b,d-1)&&(b===0||win(U|x,S,b-1,d-1))){winVal=true;break;}}m.set(k,winVal);return winVal;}
if(win(0,0,e,want-1)||!win(0,0,e,want))throw Error([A,B,e,want]);out.push(want);
}
return out;}
for(const [A,B] of [[2,2],[2,3],[2,4],[2,5],[3,3],[3,4]])console.log([A,B,price(A,B)]);

function universalFano(){
 const all=127,lines=[0,1,2,3,4,5,6].flatMap(i=>[[0,1,3],[0,1,5]].map(a=>a.reduce((s,x)=>s|1<<((x+i)%7),0)));
 function pop(x){let z=0;for(;x;x&=x-1)z++;return z;}
 const done=s=>Boolean(s&1)||pop(s)>=4||(pop(s)===3&&!lines.includes(s));
 const result=[];
 for(let e=0;e<6;e++){const memo=new Map();
  function win(u,s,f,d){if(done(s))return true;if(!d)return false;const k=[u,s,f,d].join(",");if(memo.has(k))return memo.get(k);let y=false;for(let i=0;i<7;i++){const x=1<<i;if(!(u&x)&&win(u|x,s|x,f,d-1)&&(!f||win(u|x,s,f-1,d-1))){y=true;break;}}memo.set(k,y);return y;}
  const adaptive=Array.from({length:8},(_,x)=>x).find(x=>win(0,0,e,x))??null;
  let fixed=Infinity;for(let u=1;u<=all;u++)if(pop(u)<fixed){let ok=true;for(let m=u;;m=(m-1)&u){if(pop(m)<=e&&!done(u^m)){ok=false;break;}if(!m)break;}if(ok)fixed=pop(u);}
  result.push([adaptive,Number.isFinite(fixed)?fixed:null]);
 }
 if(JSON.stringify(result)!=="[[1,1],[4,4],[5,6],[6,7],[null,null],[null,null]]")throw Error("Fano");
 console.log({universalFano:result});
}
universalFano();

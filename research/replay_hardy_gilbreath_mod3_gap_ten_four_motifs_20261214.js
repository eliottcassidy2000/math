function D(a){return a.slice(1).map((v,i)=>Math.abs(v-a[i]));}
function apex(a){while(a.length>1)a=D(a);return a[0];}
const motifs=["215","451","154","512"];
const v2=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c));
let pairs=0,trips=0,M=new Set();
for(let r0 of [1,2])for(let a=1;a<=5;a++)for(let b=1;b<=5;b++){
 const r1=(r0+2*a)%3,r2=(r1+2*b)%3;if(!r1||!r2)continue;pairs++;
 const u=Math.abs(a-b);
 if((a<=4&&b<=4&&u>2)||u===3)throw Error('pair');
 for(let c=1;c<=5;c++)if((r2+2*c)%3){trips++;
   const h=v2(a,b,c);if(h>3)throw Error('height four');if(h===3)M.add([a,b,c].join(''));
 }
}
if([...M].sort().join()!==motifs.slice().sort().join())throw Error([...M]);
const expected=[[1,1,2,1,5],[1,1,2,4,5,1],[1,1,2,3,1,5,4,3],[1,1,2,1,3,5,4,3,5,1,2,1]];
for(let i=0;i<motifs.length;i++){
 let A=[{a:[1,1,2],r:11%3}],found=null;
 while(A[0].a.length<expected[i].length&&!found){
  const B=[];
  outer:for(const {a,r} of A)for(let x=1;x<=5;x++){
    const s=(r+2*x)%3;if(!s)continue;
    const m=a.slice(-2).join('')+x;if(motifs.includes(m)&&m!==motifs[i])continue;
    const b=[...a,x];if(apex(b)>1){found=b;break outer;}
    B.push({a:b,r:s});
  }
  A=B;
 }
 if(String(found)!==String(expected[i]))throw Error([i,found]);
}
if(apex([2,3,5,7,11,13,23])!==3)throw Error('prime subsequence');
console.log({pairs,trips,motifs:[...M],oneMotifFirstFailures:expected});

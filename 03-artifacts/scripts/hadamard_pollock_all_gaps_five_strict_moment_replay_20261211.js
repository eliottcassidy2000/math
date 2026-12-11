const fixtures={"2":[[0,24,27,45],[1,18,34,43]],"3":[[0,56,84,154],[15,25,107,147]],"4":[[0,9,23,30],[1,7,26,28]],"5":[[0,4,6,12,18],[1,3,5,14,17]],"6":[[0,4,8,13],[1,2,10,12]],"9":[[0,14,36,60],[3,9,39,59]],"11":[[0,4,16,25,34],[1,3,15,27,33]],"17":[[0,4,14,23,32],[1,3,13,25,31]],"23":[[0,4,12,21,30],[1,3,11,23,29]],"29":[[0,4,10,19,28],[1,3,9,21,27]],"35":[[1,5,7,13],[0,6,8,12]],"41":[[0,4,6,15,24],[1,3,5,17,23]],"47":[[0,4,22,34,46],[1,3,21,36,45]],"53":[[0,4,20,32,44],[1,3,19,34,43]],"59":[[0,4,18,30,42],[1,3,17,32,41]]};
const pow=(A,r)=>A.reduce((s,x)=>s+BigInt(x)**BigInt(r),0n);
function make(g){if(fixtures[g])return fixtures[g];if(g%2===0){let t=g/2;return [[0,3,t+1,t+2],[1,2,t,t+3]];}
if(g%6===1){const t=(g+35)/3;return [[-4,2,8,t,t+4],[-3,0,9,t+1,t+3]];}
if(g%6===3){const t=(g-15)/3;return [[-4,-2,t,t+4],[-5,-1,t+1,t+3]];}
const t=(g-35)/3;return [[-4,2,8,t,t+4],[-5,4,7,t+1,t+3]];}
function check(p,g){const [A,B]=p;if(A.length!==B.length||A.length>5||new Set([...A,...B]).size!==A.length+B.length||pow(A,1)!==pow(B,1)||pow(A,2)!==pow(B,2)||((pow(A,3)-pow(B,3))**2n)!==(6n*BigInt(g))**2n)throw Error('witness '+g);}
for(let g=1;g<=20000;g++)check(make(g),g);
function minima(M){const map=new Map,ans={};for(let a=1;a<M-1;a++)for(let b=a+1;b<M;b++)for(let c=b+1;c<=M;c++){const k=(a+b+c)+4*M*(a*a+b*b+c*c);if(!map.has(k))map.set(k,[]);map.get(k).push([a,b,c]);}
for(let a=1;a<M-2;a++)for(let b=a+1;b<M-1;b++)for(let c=b+1;c<M;c++)for(let d=c+1;d<=M;d++){const k=(a+b+c+d)+4*M*(a*a+b*b+c*c+d*d);for(const U of map.get(k)??[]){const B=[a,b,c,d];if(U.some(x=>B.includes(x)))continue;const q=Math.abs(Number(pow(U,3)-pow(B,3)))/6,H=Math.max(U[2],d);ans[q]=Math.min(ans[q]??Infinity,H);}}
return [ans[2],ans[4],ans[6]];}
const result={gapsChecked:20000,fourStrictMinima:minima(45)};if(result.fourStrictMinima.join()!=="45,30,13")throw Error("minimum mismatch");

console.log(result);

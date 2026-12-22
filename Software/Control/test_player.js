/* Smoke test the generated page's script and its non-WebGL fallback. Run with Node. */
const fs=require('fs'),vm=require('vm'),path=require('path');
const page=fs.readFileSync(process.argv[2] || path.join(__dirname,'../../Simulation/Kinematics/playback.html'),'utf8').split('<script>')[1].split('</script>')[0];
const contexts={},ctx=new Proxy({},{get:()=>()=>{}});
function elt(id){return {value:id==='metric'?8:1,clientWidth:650,clientHeight:360,append(){},getContext:t=>t==='webgl'?null:ctx}}
const state={console,window:{},devicePixelRatio:1,document:{body:{dataset:{}},getElementById:n=>contexts[n]??=elt(n),createElement:elt},atob,requestAnimationFrame:()=>1,cancelAnimationFrame:()=>{}};
vm.runInNewContext(page+String.raw`
let checks=0;
for (let id of Object.keys(tracks)) {
 setTrack(id);
 if(buf.length!==track.n*170)throw Error('size');
 for(let j=0;j<track.n;j++){
 let f=frame(j);if(!Number.isFinite(f[0])||f[39]<-1e-4||j>0&&f[0]<=frame(j-1)[0])throw Error('range');
 if(id!=='joint_pan'&&f[36]>.0001)throw Error('tilt');
 checks++;
 }
 $('sing').onclick();$('reset').onclick();
 for(let x of [2,8,14,20,26,37]){$('metric').value=x;graph()}
 idx=0;$('play').onclick();tick(0);tick(20000);if(idx!==track.n-1||playing)throw Error('end');
}
console.log('Player OK', Object.keys(tracks).length, checks);
`,state);

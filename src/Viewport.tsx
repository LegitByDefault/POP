import { useEffect, useRef } from 'react';
import * as THREE from 'three';
import { STLLoader } from 'three/examples/jsm/loaders/STLLoader.js';
import { OBJLoader } from 'three/examples/jsm/loaders/OBJLoader.js';
import { GLTFLoader } from 'three/examples/jsm/loaders/GLTFLoader.js';

type Info={dimensions:string;meshes:number;format:string};
type Props={running:boolean;cutaway:boolean;showTracers:boolean;view:string;modelUrl:string|null;modelFormat:string;onModelInfo:(info:Info|null)=>void;onModelError:(error:string)=>void};
export default function Viewport({running,cutaway,showTracers,view,modelUrl,modelFormat,onModelInfo,onModelError}:Props){
 const host=useRef<HTMLDivElement>(null);const runningRef=useRef(running);runningRef.current=running;
 const state=useRef<{scene:THREE.Scene;camera:THREE.PerspectiveCamera;renderer:THREE.WebGLRenderer;tracers:THREE.Mesh[];sample:THREE.Group;imported:THREE.Group|null}|null>(null);
 useEffect(()=>{
  if(!host.current)return;
  const scene=new THREE.Scene();scene.background=new THREE.Color('#111923');
  const camera=new THREE.PerspectiveCamera(42,1,.01,10000);camera.position.set(5.6,4.1,7.2);
  const renderer=new THREE.WebGLRenderer({antialias:true});renderer.setPixelRatio(Math.min(devicePixelRatio,2));renderer.localClippingEnabled=true;host.current.appendChild(renderer.domElement);
  scene.add(new THREE.HemisphereLight(0xc8dcff,0x202938,2));const key=new THREE.DirectionalLight(0xffffff,2.4);key.position.set(4,7,5);scene.add(key);
  const grid=new THREE.GridHelper(14,28,0x344355,0x243140);grid.position.y=-1.45;scene.add(grid);
  const sample=new THREE.Group();scene.add(sample);
  const wallMat=new THREE.MeshStandardMaterial({color:0x65788e,metalness:.45,roughness:.34,side:THREE.DoubleSide,clippingPlanes:[new THREE.Plane(new THREE.Vector3(0,0,1),0)]});
  const shell=new THREE.Mesh(new THREE.CylinderGeometry(1,1,7,64,1,true),wallMat);shell.rotation.z=Math.PI/2;shell.rotation.x=Math.PI/2;sample.add(shell);
  const rimMat=new THREE.MeshStandardMaterial({color:0x8fa4ba,metalness:.55,roughness:.3});
  for(const x of [-3.5,3.5]){const rim=new THREE.Mesh(new THREE.TorusGeometry(1,.055,12,64),rimMat);rim.rotation.y=Math.PI/2;rim.position.x=x;sample.add(rim);}
  const tracers:THREE.Mesh[]=[];const tracerMat=new THREE.MeshBasicMaterial({color:0x42d6e8});
  for(let i=0;i<90;i++){const m=new THREE.Mesh(new THREE.SphereGeometry(.025,8,8),tracerMat);m.position.set((Math.random()-.5)*7,(Math.random()-.5)*1.35,(Math.random()-.5)*1.35);sample.add(m);tracers.push(m);}
  const axes=new THREE.AxesHelper(1.2);axes.position.set(-4.1,-1.25,-1.3);scene.add(axes);
  const resize=()=>{if(!host.current)return;const w=host.current.clientWidth,h=host.current.clientHeight;camera.aspect=w/h;camera.updateProjectionMatrix();renderer.setSize(w,h);};resize();
  let drag=false,pan=false,lastX=0,lastY=0;const el=renderer.domElement;
  const down=(e:PointerEvent)=>{drag=true;pan=e.button===2;lastX=e.clientX;lastY=e.clientY;el.setPointerCapture(e.pointerId);};
  const move=(e:PointerEvent)=>{if(!drag)return;const dx=e.clientX-lastX,dy=e.clientY-lastY;lastX=e.clientX;lastY=e.clientY;if(pan){camera.position.x-=dx*.008;camera.position.y+=dy*.008;}else{camera.position.applyAxisAngle(new THREE.Vector3(0,1,0),-dx*.008);camera.position.y=Math.max(-800,Math.min(800,camera.position.y+dy*.018));}camera.lookAt(0,0,0);};
  const up=()=>{drag=false;};const wheel=(e:WheelEvent)=>{camera.position.multiplyScalar(e.deltaY>0?1.08:.92);};const context=(e:Event)=>e.preventDefault();
  el.addEventListener('pointerdown',down);el.addEventListener('pointermove',move);el.addEventListener('pointerup',up);el.addEventListener('wheel',wheel);el.addEventListener('contextmenu',context);
  let alive=true;const animate=()=>{if(!alive)return;if(runningRef.current)tracers.forEach(p=>{p.position.x+=.018;if(p.position.x>3.55)p.position.x=-3.55;});renderer.render(scene,camera);requestAnimationFrame(animate);};animate();
  const observer=new ResizeObserver(resize);observer.observe(host.current);state.current={scene,camera,renderer,tracers,sample,imported:null};
  return()=>{alive=false;observer.disconnect();el.removeEventListener('pointerdown',down);el.removeEventListener('pointermove',move);el.removeEventListener('pointerup',up);el.removeEventListener('wheel',wheel);el.removeEventListener('contextmenu',context);renderer.dispose();host.current?.removeChild(renderer.domElement);state.current=null;};
 },[]);
 useEffect(()=>{
  const s=state.current;if(!s)return;
  s.sample.visible=!modelUrl;
  if(!modelUrl){if(s.imported){s.scene.remove(s.imported);s.imported=null;}onModelInfo(null);return;}
  let cancelled=false;
  const finish=(root:THREE.Object3D)=>{
   if(cancelled)return;
   const group=new THREE.Group();group.add(root);
   let box=new THREE.Box3().setFromObject(group);
   if(box.isEmpty()){onModelError('The file loaded but contains no renderable geometry.');return;}
   const size=box.getSize(new THREE.Vector3());const center=box.getCenter(new THREE.Vector3());
   group.position.sub(center);
   const maxDim=Math.max(size.x,size.y,size.z);
   if(maxDim>0){const visualScale=7/maxDim;group.scale.setScalar(visualScale);}
   group.traverse(o=>{if(o instanceof THREE.Mesh){o.castShadow=true;o.receiveShadow=true;if(Array.isArray(o.material))o.material.forEach(m=>{m.side=THREE.DoubleSide});else o.material.side=THREE.DoubleSide;}});
   if(s.imported){s.scene.remove(s.imported);s.imported.traverse(o=>{if(o instanceof THREE.Mesh){o.geometry.dispose();const mats=Array.isArray(o.material)?o.material:[o.material];mats.forEach(m=>m.dispose());}});}
   s.imported=group;s.scene.add(group);s.camera.position.set(5.6,4.1,7.2);s.camera.lookAt(0,0,0);
   onModelInfo({dimensions:`${size.x.toPrecision(4)} × ${size.y.toPrecision(4)} × ${size.z.toPrecision(4)} (file units)`,meshes:countMeshes(root),format:modelFormat});
  };
  const fail=(e:unknown)=>{if(!cancelled)onModelError(e instanceof Error?e.message:'Unable to load this model file.');};
  const url=modelUrl;
  if(modelFormat==='STL'){new STLLoader().load(url,g=>{const m=new THREE.Mesh(g,new THREE.MeshStandardMaterial({color:0x8299b1,metalness:.2,roughness:.55,side:THREE.DoubleSide}));finish(m);},undefined,fail);}
  else if(modelFormat==='OBJ'){new OBJLoader().load(url,finish,undefined,fail);}
  else new GLTFLoader().load(url,g=>finish(g.scene),undefined,fail);
  return()=>{cancelled=true;};
 },[modelUrl,modelFormat,onModelInfo,onModelError]);
 useEffect(()=>{const s=state.current;if(!s)return;const clip=cutaway?[new THREE.Plane(new THREE.Vector3(0,0,1),0)]:[];s.scene.traverse(o=>{if(o instanceof THREE.Mesh){const mats=Array.isArray(o.material)?o.material:[o.material];mats.forEach(m=>{m.clippingPlanes=clip;});}});s.tracers.forEach(t=>t.visible=showTracers);},[cutaway,showTracers,modelUrl]);
 useEffect(()=>{const s=state.current;if(!s)return;const presets:Record<string,THREE.Vector3>={'Perspective':new THREE.Vector3(5.6,4.1,7.2),'Inlet / Side':new THREE.Vector3(0,1,9),'Outlet':new THREE.Vector3(0,1,-9),'Top':new THREE.Vector3(0,9,.01),'Bottom':new THREE.Vector3(0,-9,.01),'Front':new THREE.Vector3(9,1,0),'Rear':new THREE.Vector3(-9,1,0)};s.camera.position.copy(presets[view]??presets.Perspective);s.camera.lookAt(0,0,0);},[view]);
 return <div className="viewport" ref={host}><div className="viewport-overlay">{modelUrl?'IMPORTED MODEL':'SAMPLE GEOMETRY'} <span>·</span> VIEWPORT PREVIEW</div></div>;
}
function countMeshes(root:THREE.Object3D){let n=0;root.traverse(o=>{if(o instanceof THREE.Mesh)n++;});return n;}

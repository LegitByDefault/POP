import { useEffect, useRef } from 'react';
import * as THREE from 'three';

type Props = { running: boolean; cutaway: boolean; showTracers: boolean; view: string };
export default function Viewport({ running, cutaway, showTracers, view }: Props) {
  const host = useRef<HTMLDivElement>(null);
  const state = useRef<{ scene: THREE.Scene; camera: THREE.PerspectiveCamera; renderer: THREE.WebGLRenderer; tracers: THREE.Mesh[]; frame: number; angle: number } | null>(null);

  useEffect(() => {
    if (!host.current) return;
    const scene = new THREE.Scene(); scene.background = new THREE.Color('#111923');
    const camera = new THREE.PerspectiveCamera(42, 1, 0.1, 100); camera.position.set(5.6, 4.1, 7.2);
    const renderer = new THREE.WebGLRenderer({ antialias: true }); renderer.setPixelRatio(Math.min(devicePixelRatio, 2)); renderer.localClippingEnabled = true; renderer.shadowMap.enabled = true;
    host.current.appendChild(renderer.domElement);
    scene.add(new THREE.HemisphereLight(0xc8dcff, 0x202938, 2.0));
    const key = new THREE.DirectionalLight(0xffffff, 2.4); key.position.set(4, 7, 5); scene.add(key);
    const grid = new THREE.GridHelper(14, 28, 0x344355, 0x243140); grid.position.y = -1.45; scene.add(grid);
    const group = new THREE.Group(); scene.add(group);
    const wallMat = new THREE.MeshStandardMaterial({ color: 0x65788e, metalness: .45, roughness: .34, side: THREE.DoubleSide, clippingPlanes: [new THREE.Plane(new THREE.Vector3(0,0,1), 0)] });
    const shell = new THREE.Mesh(new THREE.CylinderGeometry(1,1,7,64,1,true), wallMat); shell.rotation.z = Math.PI/2; shell.rotation.x = Math.PI/2; group.add(shell);
    const rimMat = new THREE.MeshStandardMaterial({color:0x8fa4ba, metalness:.55, roughness:.3});
    for (const x of [-3.5,3.5]) { const rim = new THREE.Mesh(new THREE.TorusGeometry(1,.055,12,64),rimMat); rim.rotation.y=Math.PI/2; rim.position.x=x; group.add(rim); }
    const inner = new THREE.Mesh(new THREE.CylinderGeometry(.92,.92,7,48,1,true), new THREE.MeshBasicMaterial({color:0x26394c, side:THREE.BackSide, transparent:true, opacity:.24})); inner.rotation.z=Math.PI/2; inner.rotation.x=Math.PI/2; group.add(inner);
    const tracerMat = new THREE.MeshBasicMaterial({color:0x42d6e8});
    const tracers: THREE.Mesh[]=[];
    for(let i=0;i<90;i++){ const m=new THREE.Mesh(new THREE.SphereGeometry(.025,8,8),tracerMat); m.position.set((Math.random()-.5)*7,(Math.random()-.5)*1.35,(Math.random()-.5)*1.35); group.add(m); tracers.push(m); }
    const axes = new THREE.AxesHelper(1.2); axes.position.set(-4.1,-1.25,-1.3); scene.add(axes);
    let alive=true; let angle=0;
    const resize=()=>{ if(!host.current)return; const w=host.current.clientWidth,h=host.current.clientHeight; camera.aspect=w/h; camera.updateProjectionMatrix(); renderer.setSize(w,h); }; resize();
    let drag=false, pan=false, lastX=0,lastY=0;
    const el=renderer.domElement;
    const down=(e:PointerEvent)=>{drag=true;pan=e.button===2;lastX=e.clientX;lastY=e.clientY;el.setPointerCapture(e.pointerId);};
    const move=(e:PointerEvent)=>{if(!drag)return;const dx=e.clientX-lastX,dy=e.clientY-lastY;lastX=e.clientX;lastY=e.clientY;if(pan){camera.position.x-=dx*.008;camera.position.y+=dy*.008;}else{angle+=dx*.008;camera.position.applyAxisAngle(new THREE.Vector3(0,1,0),-dx*.008);camera.position.y=Math.max(-8,Math.min(8,camera.position.y+dy*.018));}camera.lookAt(0,0,0);};
    const up=()=>{drag=false;}; const wheel=(e:WheelEvent)=>{camera.position.multiplyScalar(e.deltaY>0?1.08:.92);}; const context=(e:Event)=>e.preventDefault();
    el.addEventListener('pointerdown',down);el.addEventListener('pointermove',move);el.addEventListener('pointerup',up);el.addEventListener('wheel',wheel);el.addEventListener('contextmenu',context);
    const animate=()=>{if(!alive)return; if(running){for(const p of tracers){p.position.x+=.018;if(p.position.x>3.55)p.position.x=-3.55;}}renderer.render(scene,camera);state.current={scene,camera,renderer,tracers,frame:0,angle};requestAnimationFrame(animate);};animate();
    const observer=new ResizeObserver(resize);observer.observe(host.current);
    return()=>{alive=false;observer.disconnect();el.removeEventListener('pointerdown',down);el.removeEventListener('pointermove',move);el.removeEventListener('pointerup',up);el.removeEventListener('wheel',wheel);el.removeEventListener('contextmenu',context);renderer.dispose();host.current?.removeChild(renderer.domElement);};
  },[running]);
  useEffect(()=>{const s=state.current;if(!s)return;const meshes=s.scene.children.flatMap(o=>o instanceof THREE.Group?o.children:[]).filter((o):o is THREE.Mesh=>o instanceof THREE.Mesh);const wall=meshes.find(m=>m.material instanceof THREE.MeshStandardMaterial);if(wall && wall.material instanceof THREE.MeshStandardMaterial)wall.material.clippingPlanes=cutaway?[new THREE.Plane(new THREE.Vector3(0,0,1),0)]:[];s.tracers.forEach(t=>t.visible=showTracers);},[cutaway,showTracers]);
  useEffect(()=>{const s=state.current;if(!s)return;const presets:Record<string,THREE.Vector3>={'Perspective':new THREE.Vector3(5.6,4.1,7.2),'Inlet / Side':new THREE.Vector3(0,1,9),'Outlet':new THREE.Vector3(0,1,-9),'Top':new THREE.Vector3(0,9,.01),'Bottom':new THREE.Vector3(0,-9,.01),'Front':new THREE.Vector3(9,1,0),'Rear':new THREE.Vector3(-9,1,0)};s.camera.position.copy(presets[view]??presets.Perspective);s.camera.lookAt(0,0,0);},[view]);
  return <div className="viewport" ref={host}><div className="viewport-overlay">SAMPLE GEOMETRY <span>·</span> CUTAWAY PREVIEW</div></div>;
}
from PIL import Image
src = r"F:\计算物理期末大作业\新建文件夹\PhysicalSimulation\fig\electrodynamics_icon.png"
dst = r"F:\计算物理期末大作业\新建文件夹\PhysicalSimulation\build_exe\icon.ico"
im = Image.open(src).convert("RGBA")
master = im.resize((256, 256), Image.LANCZOS)
master.save(dst, format="ICO",
            sizes=[(16,16),(24,24),(32,32),(48,48),(64,64),(96,96),(128,128),(256,256)])
with Image.open(dst) as chk:
    print("ico sizes:", sorted(chk.info.get("sizes", [])))

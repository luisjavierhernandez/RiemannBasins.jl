# Entorno de Julia para los scripts de vídeo y animación.
#
# Ejecutar una sola vez, desde la carpeta raíz del repositorio:
#     julia animations/setup_env.jl
#
# Crea animations/Project.toml con RiemannBasins enlazado en modo desarrollo
# (usa siempre el código de ../src) y los paquetes que solo necesitan los
# scripts de vídeo, para que no sean dependencias de RiemannBasins.jl.
#
# Después, los scripts se ejecutan con:
#     julia --project=animations animations/gen_julia_frames.jl
#     julia --project=animations animations/gen_mandelbrot_video.jl

using Pkg
Pkg.activate(@__DIR__)
Pkg.develop(path = joinpath(@__DIR__, ".."))
Pkg.add(["Luxor", "Images", "FileIO", "ImageIO", "Colors",
         "Statistics", "Printf", "Distributed"])
Pkg.instantiate()
Pkg.status()

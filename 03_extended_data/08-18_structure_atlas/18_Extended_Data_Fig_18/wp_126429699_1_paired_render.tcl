# Publication render wrapper for WP_126429699.1: overview then mutation zoom
source "inputs/vmd/wp_126429699_1.vmd"
display resize 1800 1350
display update
after 350
render TachyonInternal "outputs/structures/wp_126429699_1_global.tga"
puts "RENDER_DONE WP_126429699.1 global molecules=[molinfo num]"
mol delete all
draw delete all
source "inputs/vmd/wp_126429699_1_mutation_zoom.vmd"
display resize 1800 1350
display update
after 350
render TachyonInternal "outputs/structures/wp_126429699_1_zoom.tga"
puts "RENDER_DONE WP_126429699.1 zoom molecules=[molinfo num]"
quit

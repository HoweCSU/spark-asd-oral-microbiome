# Publication render wrapper for WP_012806389.1: overview then mutation zoom
source "inputs/vmd/wp_012806389_1.vmd"
display resize 1800 1350
display update
after 350
render TachyonInternal "outputs/structures/wp_012806389_1_global.tga"
puts "RENDER_DONE WP_012806389.1 global molecules=[molinfo num]"
mol delete all
draw delete all
source "inputs/vmd/wp_012806389_1_mutation_zoom.vmd"
display resize 1800 1350
display update
after 350
render TachyonInternal "outputs/structures/wp_012806389_1_zoom.tga"
puts "RENDER_DONE WP_012806389.1 zoom molecules=[molinfo num]"
quit

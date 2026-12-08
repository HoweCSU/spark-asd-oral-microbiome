# Publication render wrapper for WP_018499520.1: overview then mutation zoom
source "inputs/vmd/wp_018499520_1.vmd"
display resize 1800 1350
display update
after 350
render TachyonInternal "outputs/structures/wp_018499520_1_global.tga"
puts "RENDER_DONE WP_018499520.1 global molecules=[molinfo num]"
mol delete all
draw delete all
source "inputs/vmd/wp_018499520_1_mutation_zoom.vmd"
display resize 1800 1350
display update
after 350
render TachyonInternal "outputs/structures/wp_018499520_1_zoom.tga"
puts "RENDER_DONE WP_018499520.1 zoom molecules=[molinfo num]"
quit

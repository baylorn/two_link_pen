#!/bin/bash

# Create a master animation combining all 5 scenarios with labels
# Each video will be displayed in sequence with text overlay

INPUT_DIR="./animations"
OUTPUT_FILE="./ME8200_complete_animation.mp4"

# Get video properties (assuming all are same resolution/fps)
VIDEO1="$INPUT_DIR/part2_free_swing_anim.mp4"
VIDEO2="$INPUT_DIR/part4_lqr_anim.mp4"
VIDEO3="$INPUT_DIR/part5_swingup_anim.mp4"
VIDEO4="$INPUT_DIR/part6_python_collocation_anim.mp4"
VIDEO5="$INPUT_DIR/part7_equilibria_tour_anim.mp4"

# Create concat demuxer file
cat > concat_list.txt << 'CONCAT'
file './animations/part2_free_swing_anim.mp4'
file './animations/part4_lqr_anim.mp4'
file './animations/part5_swingup_anim.mp4'
file './animations/part6_python_collocation_anim.mp4'
file './animations/part7_equilibria_tour_anim.mp4'
CONCAT

echo "Creating merged animation with labels..."
ffmpeg -f concat -safe 0 -i concat_list.txt \
  -vf "drawtext=fontfile=/Windows/Fonts/arial.ttf:text='(1) Free Swing (u=0)':fontsize=24:fontcolor=white:x=10:y=10:enable='between(t,0,1)',\
       drawtext=fontfile=/Windows/Fonts/arial.ttf:text='(2) LQR Stabilization':fontsize=24:fontcolor=white:x=10:y=10:enable='between(t,${VIDEO2_DUR},${VIDEO2_END})',\
       drawtext=fontfile=/Windows/Fonts/arial.ttf:text='(3) Energy-Based Swing-Up':fontsize=24:fontcolor=white:x=10:y=10,\
       drawtext=fontfile=/Windows/Fonts/arial.ttf:text='(4) Trajectory-Optimized Swing-Up':fontsize=24:fontcolor=white:x=10:y=10,\
       drawtext=fontfile=/Windows/Fonts/arial.ttf:text='(5) Equilibria Tour':fontsize=24:fontcolor=white:x=10:y=10" \
  -c:v libx264 -preset medium -crf 23 \
  "$OUTPUT_FILE"

echo "Merged animation saved to: $OUTPUT_FILE"

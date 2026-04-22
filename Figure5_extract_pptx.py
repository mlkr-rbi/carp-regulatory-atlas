"""Extract embedded images from Figure5_v4.pptx.

The charts in the original slide are rasterized pictures, not native
PowerPoint chart objects, so numerical data cannot be read directly from
the pptx — values for the stacked bar chart were transcribed from the
rendered image labels into Figure5_bar_chart.tsv.
"""

import os
from pptx import Presentation

prs = Presentation("Figure5_v4.pptx")
os.makedirs("Figure5_images", exist_ok=True)

slide = prs.slides[0]
for shape_idx, shape in enumerate(slide.shapes):
    if shape.shape_type == 13:  # PICTURE
        img = shape.image
        ext = img.content_type.split("/")[-1]
        safe_name = shape.name.replace(";", "_").replace(" ", "_")
        fname = f"Figure5_images/shape_{shape_idx}_{safe_name}.{ext}"
        with open(fname, "wb") as f:
            f.write(img.blob)
        print(f"{fname}  left={shape.left}  top={shape.top}  "
              f"w={shape.width}  h={shape.height}")

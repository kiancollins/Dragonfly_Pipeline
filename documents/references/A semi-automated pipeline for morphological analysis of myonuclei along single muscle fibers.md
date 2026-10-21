
**Abstract**
Manual analysis of myonuclear number, orientation, morphology is time consuming and subject to error/bias
- Workflow combines
	- FIJI preprocessing
	- Python scripts
- Analysis incorporates
	- Morphometric parameters
		- Nuclear position
		- Nuclear shape
		- 3D Orientation
	- Spatial Patterns
		- Centroid-to-skeleton distance
		- Nearest-neighbor relationships
- Outputs
	- per-fiber & biopsy level summaries integrated with Imaris metrics


**Pipeline**
1. Quantification of myonuclear number along the length of individual fibers
2. Classification of each myonucleus into predefined morphological categories
3. Assessment of local clustering by quantifying the number of similarly shaped myonuclei within a fixed radius
4. Quantification of the long-axis orientation of each myonucleus relative to the long-axis of the single fiber.
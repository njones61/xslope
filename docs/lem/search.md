# Automated Search Algorithms

The critical slip surface is the one with the lowest factor of safety, and you rarely know in
advance where it is. A search finds it by solving many trial surfaces, starting from a circle
or a non-circular surface that you enter.

To run a search in Studio:

1. Click **Circles** or **Non-circular pts** in the **Inputs** tree and enter a starting
   surface. **Generate starting circles…** and **Generate from the weak zone…** build one from
   the geometry.
2. Click **Run LEM…**, choose a **Method**, and set **Analysis** to `Auto search`.
3. Click **Run**. The **LEM · Search** tab shows every surface the search tried in gray and
   the critical surface in red. The dots are the circle centers, and the green line is the
   path of the search.

![The LEM Search tab after a circular search on a dam](../studio/images/analysis_lem_search.png){width=708}

The kind of search depends on the slope:

| Slope | Search |
| --- | --- |
| One likely slide, such as a uniform embankment | Circular, from a starting circle |
| Several possible slides, such as a layered foundation, a bench, or a dam with two faces | Circular, with **Grid search** on |
| A thin weak layer | Non-circular, with points along the layer |

## Circular Searches

The search tries nine circle centers on a square grid around the center of the starting
circle. At each one it varies the depth of the circle to find the lowest factor of safety:

![A square grid of nine centers above a slope](images/autosearch_grid1.png)

If one of the outer centers gives the lowest value, the grid moves there. Here the lowest was
at the upper right, and then at the middle right:

![The grid moved to the upper right center](images/autosearch_grid2.png)

![The grid moved again, to the middle right center](images/autosearch_grid3.png)

When the middle center is the lowest, the grid shrinks by half:

![A grid half the size around the same center](images/autosearch_grid4.png)

The search stops when smaller grids no longer change the third decimal place of the factor of
safety.

### Starting Circles {#several-starting-circles-are-not-several-searches}

A search finds the lowest factor of safety near its starting circle and can miss a lower one
elsewhere. On the James Bay dike of
[Tutorial LEM-10](../tutorials/lem10_global_minimum.md#part-b-the-james-bay-dike), a
reasonable starting circle leads to a slide that comes out on the berm, with a factor of
safety of 1.743:

![The slide found from one starting circle, which comes out on the berm, FS = 1.743](../tutorials/images/lem10_vp75_single.png){width=1000}

The critical slide passes under the berm, and its factor of safety is 1.421:

![The critical slide, which passes under the berm, FS = 1.421](../tutorials/images/lem10_vp75_grid.png){width=1000}

Entering more circles doesn't make the search cover more of the slope. It tests each circle
once, keeps the best, and refines only that one. To compare slides in different parts of the
slope, use the grid search. To study one of them, enter a single circle there.

### Grid Search {#grid-seeding-global-search}

Tick **Grid search** in the Run LEM dialog when you don't know where the critical circle is.
XSLOPE tries about 300 circles, shallow to deep, across the whole slope, as well as any
starting circles you entered. It then refines up to four of the best. This takes a few times
longer than an ordinary search and needs no starting circle.

It differs from an ordinary search in two ways:

- It reports the lowest factor of safety anywhere in the model, which may be on a minor
  feature such as a steep fill face. A starting circle or a search window keeps the search on
  the slide you want.
- It skips slides thinner than 5% of the slope height. A cohesionless slope can fail in just
  such a thin slide along its face. To find it, search from a starting circle.

### Search Window {#search-window-limits}

A search window keeps the search in one part of the slope, such as the upper bench of an
excavation. Fill in the **Search window** fields in the **Circles** editor. The preview marks
the entry and exit ranges on the ground surface:

![The Circles editor with entry and exit ranges set in the search window](../studio/images/editing_circles_editor.png){width=1200}

| Field | Limit |
| --- | --- |
| **Entry x** | Where the circle meets the ground at the uphill end |
| **Exit x** | Where it meets the ground at the downhill end |
| **Center box x**, **Center box y** | Where the circle's center can be |
| **Max tangent depth** | The lowest elevation the circle can reach |
| **Min slip depth** | The least depth of the slide below the ground surface |

A blank field sets no limit, and a range needs both of its ends. If the factor of safety is
lowest at the edge of the window, a lower one probably lies outside it.

**Min slip depth** keeps thin slides along the face out of any circular or non-circular
search. The Run LEM dialog has the same setting under **Ignore surficial (skin) failures**.

## Non-Circular Searches {#non-circular-failure-surfaces}

A circle can't follow a thin weak layer. A non-circular surface can: it runs along the layer
and turns up to the ground at each end. Enter its points from left to right in the
**Non-circular pts** editor, and set how the search may move each one:

| Movement | Point inside the slope | End point |
| --- | --- | --- |
| **Free** | Moves at right angles to the surface | Slides along the ground |
| **Horiz** | Moves left and right only | Slides along the ground |
| **Fixed** | Stays where it is | Stays where it is |

Use **Horiz** for the points in a weak layer, so that they stay in it.

The search moves one point at a time and keeps each move that lowers the factor of safety.
When no move helps, it takes smaller steps, until the factor of safety stops changing. Here
the surface follows a soft clay layer between two sands:

![A non-circular search along a soft clay layer, with the trial surfaces in gray and the critical surface in red](sample_images/noncircular_search_results.png){width=1000}

The search passes over shapes that can't slide:

- **Steeper than 65°.** A steep segment near the toe can give a false low factor of safety
  with the force equilibrium methods.
- **Bent back by more than 10°.** From toe to crest, a slip surface should keep its slope or
  steepen. Where it bends back down, the soil below blocks the slide. A point you enter with a
  larger bend keeps it.

Compare the result with the critical circle. A surface along a weak layer can be far below the
circle. On a uniform slope, a large difference usually means that tension in the soil near the
crest is holding up the slide. Add a [tension crack](overview.md#tension-cracks) or turn on the
[tension cutoff](overview.md#tension-cutoff), and search again. The clay slope of
[VP78](../verification/rocscience.md#vp78) shows the effect with Spencer's method:

| Search on VP78 | Factor of safety |
| --- | :---: |
| Critical circle | 1.135 |
| Non-circular, no crack | below 0.9 |
| Non-circular, 19 ft crack | 0.97 |
| Non-circular, tension cutoff | 0.98 |

## Checking the Result

Before you use the factor of safety, look at how close the other trial surfaces come to it, how
many surfaces had no solution, and whether the crest is in tension.

### Factor of Safety by Color {#visualization-of-search-results}

Color shows how quickly the factor of safety rises away from the critical surface, and whether
slides in another part of the slope come close to it. Tick **Color search results** on the
Display panel of **LEM · Search**. Red is the lowest factor of safety and blue is the highest:

![A circular search with its trial circles colored by factor of safety](../tutorials/images/lem01_search_colored.png){width=760}

Gray centers are those where no circle could be solved. The steps on the color bar are uneven
because most of the trial circles lie close to the minimum.

### Trial Surfaces with No Solution {#trial-surfaces-the-method-could-not-solve}

Some surfaces have no valid solution with the method you chose. The search skips them, and a
circular search reports how many in the **Log** pane. This line is from Spencer's method on the
embankment of [Tutorial LEM-1](../tutorials/lem01_simple_embankment.md):

```
[⚠️ unsolved trials] Spencer could not solve 49 of 173 trial surfaces (on 49, no
interslice force inclination satisfies both force and moment equilibrium)
```

The critical surface could be among those skipped. If the count is large, run a second method,
such as Bishop's, and compare. When the cause is tension near the crest, as it is here, a
[tension crack](overview.md#tension-cracks) gives those surfaces a solution. The method pages
explain what makes a solution valid; see
[Selecting the root](spencer.md#which-root-is-the-answer) for Spencer's method.

### Tension at the Crest

When the slices at the crest have tension on their bases, the factor of safety is too high,
because soil cracks instead of carrying the tension. XSLOPE adds a note to the result:

```
Tension on the base of 3 slices near the crest. Consider adding a tension crack or turning on the tension cutoff.
```

Enter a [tension crack depth](overview.md#entering-a-crack-depth), or let the
[tension cutoff](overview.md#tension-cutoff) find it.
[Tutorial LEM-1](../tutorials/lem01_simple_embankment.md#the-fix-is-in-the-ground-not-the-settings)
does both.

The note appears when at least two slices in a row, starting from the crest, are in tension and
the largest tension is at least half the soil's cohesion. It doesn't appear when a
reinforcement line or pile crosses the slip surface.

If you have already entered a crack and the note says it is deeper than the slip surface, the
crack isn't cutting that surface. Enter a smaller depth, or set the depth to 0 and turn on the
tension cutoff.

## Searching from Python

`circular_search` and `noncircular_search` run the same searches from a script. This one
searches the Tutorial LEM-1 embankment with Spencer's method and plots the result:

```python
from xslope.fileio import load_slope_data
from xslope.search import circular_search
from xslope.plot import plot_circular_search_results

slope_data = load_slope_data("xslope_simple_embankment.xlsx")
fs_cache, converged, search_path, circle_cache = circular_search(slope_data, "spencer")

critical = fs_cache[0]          # sorted from the lowest factor of safety up
print(critical["FS"], critical["Xo"], critical["Yo"], critical["Depth"])

plot_circular_search_results(slope_data, fs_cache, search_path)
```

Add `seed="grid"` for a grid search. The [search reference](../api/search.md) lists the other
options.

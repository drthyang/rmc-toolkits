### A 3D view that the browser stopped says so and can be drawn again

- A browser can stop a page's 3D view (after a graphics reset, or when many 3D views are open in its
  tabs). The view then stood empty, with no atoms, cell or axes and no message, and "Reset view" did
  not bring it back. Every 3D view now shows "The browser stopped this 3D view." with a button,
  **Draw again**, which draws the same content from the same side. If the browser gives the view back
  by itself, the line goes away; the three axis views beside the direction sphere are then redrawn too.
- In Safari's engine the app itself caused this: every step of Atomic Density's Slice or Thickness
  slider built its 3D view anew, and after a short drag the browser had stopped the 3D views of all
  the other pages. That view is now kept while the slab moves. Opening many runs one after another
  did the same (from about the eleventh run on), because each closed 3D view stayed in memory; closed
  views are now let go.
- When the browser gives no 3D view at all, the page says so and what helps (close other tabs with 3D
  views, or reload the page). Before, the whole app stopped.
- Saving a stopped view is listed under Problems, "no picture was saved". Before, it saved an empty
  picture.

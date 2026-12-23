// Build the manual and comparison figures from the checkout, even before release.
#let manifest = toml("../typst.toml")
#import ("../" + manifest.package.entrypoint) as molchemist

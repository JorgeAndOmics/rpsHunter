# The species tree: read a Newick file and lay it out as a cladogram whose tips
# sit on the rows every figure uses. Only the branching order is drawn; branch
# lengths are ignored. Written here, without a tree package, because the
# figures need the tip order and one plain drawing, nothing else.

#' Read a Newick tree into one row per node: its number, its parent's number
#' (0 for the root) and its label (empty for an unnamed inner node).
#' Nodes are numbered in the order they are written, so a parent comes before
#' its children.
parse_newick <- function(text) {
  tokens <- regmatches(text, gregexpr("[(),;]|[^(),;]+", text))[[1]]
  tokens <- trimws(tokens)
  nodes <- list(parent = integer(0), label = character(0))
  open <- integer(0)
  closed <- 0L
  previous <- ""
  for (token in tokens[nzchar(tokens)]) {
    if (token == "(") {
      nodes <- add_node(nodes, top(open))
      open <- c(open, length(nodes$parent))
    } else if (token == ")") {
      closed <- top(open)
      open <- open[-length(open)]
    } else if (!token %in% c(",", ";")) {
      if (previous == ")") {
        nodes$label[closed] <- node_label(token)
      } else {
        nodes <- add_node(nodes, top(open), node_label(token))
      }
    }
    previous <- token
  }
  data.frame(node = seq_along(nodes$parent), parent = nodes$parent, label = nodes$label)
}

#' The innermost open node, or 0 outside every bracket.
top <- function(open) if (length(open) > 0) open[length(open)] else 0L

add_node <- function(nodes, parent, label = "") {
  list(parent = c(nodes$parent, parent), label = c(nodes$label, label))
}

#' A node's name without its branch length and quotes.
node_label <- function(token) {
  trimws(gsub("'", "", sub(":[^:]*$", "", token), fixed = TRUE))
}

#' Labels compared without regard to case, underscores or spaces.
plain_label <- function(labels) tolower(gsub("[_ ]+", " ", trimws(labels)))

#' Where each node of the tree is drawn. Tips that are configured species take
#' their species' row; an inner node sits midway between its children, one step
#' further left than its deepest child. Nodes leading to no configured species
#' are left out. Returns node, parent, label, y and x (0 at the tips).
tree_positions <- function(tree, species, species_names) {
  key <- pmax(
    match(plain_label(tree$label), plain_label(species), nomatch = 0L),
    match(plain_label(tree$label), plain_label(species_names), nomatch = 0L)
  )
  is_tip <- !tree$node %in% tree$parent
  tree$y <- ifelse(is_tip & key > 0, length(species) + 1 - key, NA_real_)
  tree$x <- ifelse(is.na(tree$y), NA_real_, 0)
  for (node in rev(tree$node[!is_tip])) {
    children <- tree$parent == node & !is.na(tree$y)
    if (any(children)) {
      tree$y[node] <- mean(range(tree$y[children]))
      tree$x[node] <- min(tree$x[children]) - 1
    }
  }
  tree[!is.na(tree$y), ]
}

#' The line pieces of the drawing: one horizontal piece into each node from its
#' parent's depth, and one vertical piece per inner node joining its children.
tree_segments <- function(positions) {
  child <- positions[positions$parent %in% positions$node, ]
  parent <- positions[match(child$parent, positions$node), ]
  across <- data.frame(x = parent$x, xend = child$x, y = child$y, yend = child$y)
  spans <- lapply(split(child$y, child$parent), range)
  inner <- positions[match(as.integer(names(spans)), positions$node), ]
  down <- data.frame(
    x = inner$x, xend = inner$x,
    y = vapply(spans, function(span) span[1], numeric(1)),
    yend = vapply(spans, function(span) span[2], numeric(1))
  )
  rbind(across, down)
}

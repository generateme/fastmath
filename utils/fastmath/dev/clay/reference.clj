(ns fastmath.dev.clay.reference
  "The reference part of a fastmath book chapter: every public var of the chapter namespace with its arglists, its
  docstring and a link to its source, grouped by the home topics registered by
  [[fastmath.dev.clay.book/defined-functions]] in chapter order. Public vars without a home topic are listed in a
  \"Not covered\" warning at the top; a finished chapter has none."
  (:require [clojure.string :as str]
            [scicloj.kindly.v4.kind :as kind]
            [scicloj.kindly.v4.api :as kindly]
            [fastmath.dev.clay.book :as book]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(def source-root
  "The root of the source links (switched to the release branch when it is published)."
  "https://github.com/generateme/fastmath/tree/master/src/")

(defn- link-target
  "A markdown link for a `[[target]]` of a docstring: an entry of this reference for a public var of `ns-sym`,
  otherwise the name as code."
  [ns-sym target]
  (if (and (not (str/includes? target "/")) (contains? (ns-publics ns-sym) (symbol target)))
    (str "[`" target "`](#" (book/anchor target) ")")
    (str "`" target "`")))

(defn- docstring->md
  "The docstring as markdown: the two-space indentation of continuation lines removed, `[[x]]` links resolved."
  [ns-sym doc]
  (-> doc
      (str/replace #"\n  " "\n")
      (str/replace #"\[\[(.+?)\]\]" (fn [[_ target]] (link-target ns-sym target)))))

(defn- entry
  [ns-sym sym]
  (let [v (ns-resolve ns-sym sym)
        {:keys [arglists doc file line macro const deprecated]} (meta v)]
    (str "##### `" sym "`"
         (when macro " ^macro^") (when const " ^const^") (when deprecated " ^deprecated^")
         " {#" (book/anchor sym) " .reference-entry}\n\n"
         (when (string? deprecated) (str "*Deprecated: " deprecated "*\n\n"))
         (when const (str "`" sym " = " (pr-str (var-get v)) "`\n\n"))
         (when arglists
           (str "::: {.reference-arglists}\n"
                (str/join "\n" (map (fn [args] (str "`" (pr-str (cons sym args)) "`  ")) arglists))
                "\n:::\n\n"))
         (when doc (str (docstring->md ns-sym doc) "\n\n"))
         (when (and file line)
           (str "[source](" source-root file "#L" line "){.reference-source}\n")))))

(defn uncovered
  "Public vars of `ns-sym` without a registered home topic, sorted."
  [ns-sym]
  (let [homed (set (mapcat second (book/topics ns-sym)))]
    (sort (remove homed (keys (ns-publics ns-sym))))))

(defn reference
  "The reference of the current chapter's namespace (see [[fastmath.dev.clay.book/chapter!]]): a \"Not covered\"
  warning when some public var has no home topic, the namespace docstring, then for each topic a `###` heading and the
  entries (`#####` headings) of its vars in the order of their \"Defined functions\" callout. Topics and entries form
  the tree of the table of contents."
  []
  (let [ns-sym (book/chapter-ns)
        missing (uncovered ns-sym)]
    (kindly/hide-code
     (kind/md
      (str/join
       "\n\n"
       (concat
        (when (seq missing)
          [(str "::: {.callout-warning title=\"Not covered\"}\nNo topic of this chapter lists: "
                (str/join ", " (map #(str "`" % "`") missing)) "\n:::")])
        (when-let [doc (:doc (meta (the-ns ns-sym)))]
          [(docstring->md ns-sym doc)])
        (mapcat (fn [[topic syms]]
                  (cons (str "### " topic " {.unnumbered}") (map (partial entry ns-sym) syms)))
                (book/topics ns-sym))))))))

(ns book.build
  "Builds the fastmath book (Clay + Quarto) from `clay/` into `docs/clay` (wiped first).
  Settings live in `clay.edn`, the chapter order in `chapters.edn` of its `:base-source-path` (`clay/`).

  CLI: `clojure -T:build clay` or `clojure -M:clay` (build), `clojure -M:clay serve [port]` (build, then Clay serves
  `docs/clay` until stopped, default http://localhost:1971/), `chapter <file>` after either (only that chapter, a path
  from `chapters.edn`, e.g. `clojure -M:clay serve 1972 chapter polynomials.clj`; `docs/clay` then holds that chapter
  only). REPL (with the `:clay` alias): `(make-book!)`, `(make-book! {:show true})`,
  `(make-book! {:source-path [\"polynomials.clj\"]})`."
  (:require [clojure.edn :as edn]
            [clojure.java.io :as io]
            [scicloj.clay.v2.api :as clay]))

(defn chapters
  "Book chapters from `chapters.edn` in Clay's `:base-source-path` (`clay.edn`): notebook paths relative to it, in
  reading order."
  []
  (edn/read-string (slurp (io/file (:base-source-path (clay/config)) "chapters.edn"))))

(defn make-book!
  "Render the book with Clay; `options` are merged over the defaults (no browser, no server; `{:show true}` starts
  Clay's server on `docs/clay`, `:port` chooses its port).
  Returns Clay's summary."
  ([] (make-book! {}))
  ([options]
   (clay/make! (merge {:source-path (chapters)
                       :format [:quarto :html]
                       :book {:favicon "clay/resources/favicon.png"
                              :title "Fastmath documentation"}
                       :show false
                       :browse false}
                      options))))

(defn- port-free?
  "Can a server bind `port` now?"
  [port]
  (try (with-open [_ (java.net.ServerSocket. (int port))] true)
       (catch java.io.IOException _ false)))

(defn- parse-args
  "`{:serve :port :chapter}` of the CLI `args`: `[serve [port]] [chapter <file>]` - none (build only), `serve` (build,
  then serve with Clay; `:port` nil - Clay picks the first free port from 1971), `chapter <file>` (only that chapter).
  Throws `ex-info` for anything else."
  [args]
  (let [usage "Usage: clojure -M:clay [serve [port]] [chapter <file>]"
        fail! (fn [message data] (throw (ex-info (str message " " usage) data)))
        [serve-args chapter-args] (split-with (complement #{"chapter"}) args)
        [command port & more] serve-args
        port-number (when port (parse-long port))
        [_ chapter & extra] chapter-args]
    (when (and (seq chapter-args) (or (nil? chapter) (seq extra)))
      (fail! (str "Unknown arguments " (pr-str chapter-args) ".") {:key :args :value args}))
    (when (and (seq serve-args) (or (not= "serve" command) (seq more)))
      (fail! (str "Unknown arguments " (pr-str serve-args) ".") {:key :args :value args}))
    (when (and port (not (and port-number (<= 1 port-number 65535))))
      (fail! (str "Port should be a number 1-65535, got " (pr-str port) ".") {:key :port :value port}))
    (cond-> {:serve (= "serve" command)}
      port-number (assoc :port port-number)
      chapter (assoc :chapter chapter))))

(defn- exit!
  [code message]
  (shutdown-agents)
  (when message (binding [*out* *err*] (println message)))
  (System/exit code))

(defn -main
  "Build the book; with `serve [port]` keep Clay's server running on `docs/clay` until stopped (Ctrl-C)."
  [& args]
  (let [{:keys [serve port chapter]} (try (parse-args args)
                                           (catch clojure.lang.ExceptionInfo e (exit! 1 (ex-message e))))
        _ (when (and port (not (port-free? port))) ;; fail before the build wipes docs/clay
            (exit! 1 (str "Port " port " is in use.")))
        _ (when (and chapter (not (some #{chapter} (chapters))))
            (exit! 1 (str "Unknown chapter " (pr-str chapter) ", expected one of " (pr-str (chapters)) ".")))
        chapters (if chapter [chapter] (chapters))
        ;; Clay rethrows when Quarto fails (e.g. on a notebook that failed to evaluate); its output above names the cause
        {:keys [info]} (try (make-book! (cond-> {:source-path chapters}
                                          serve (assoc :show true)
                                          port (assoc :port port)))
                            (catch Exception e (exit! 1 (str "Clay failed: " (ex-message e)
                                                             ", see the Clay output above."))))
        ;; Clay (checked with 2.0.24) reports a failing notebook of a multi-chapter book only by printing it: `:info`
        ;; starts with one entry per chapter, nil for a failed one (a single-chapter book rethrows instead)
        failed (keep-indexed (fn [i v] (when (nil? v) (nth chapters i))) (take (count chapters) info))]
    (cond
      (seq failed) (exit! 1 (str (count failed) " notebook(s) failed: " (pr-str (vec failed))
                                 ", see the Clay output above."))
      (not serve) (exit! 0 nil)
      :else (println "Serving the book (Ctrl-C to stop)."))))

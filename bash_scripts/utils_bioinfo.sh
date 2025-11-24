#!user/bin/env bash

# General utils for bioinformatics

# parse yaml config file recursively and export
# Usage: parse_yaml <yaml_file>

log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"
}

parse_yaml() {
    echo "parsing..."
    local yaml_file="$1"
    echo "file: $yaml_file"
    if [[ ! -f "$yaml_file" ]]; then
        echo "Error: YAML file '$yaml_file' not found!" >&2
        return 1
    fi

    # use yq to resolve yaml file
    local vars
    vars=$(yq -r 'paths(scalars) as $p | [($p | join(".")), getpath($p)] | @tsv' "$yaml_file")
    
    # export key=value
    while IFS=$'\t' read -r key value; do
        # remove leading/trailing spaces
        value=$(echo "$value" | sed 's/^ *//;s/ *$//;s/^"//;s/"$//')

        while [[ "$value" =~ \{([a-zA-Z0-9_\.]+)\} ]]; do
            local ref="${BASH_REMATCH[1]}"
            local ref_env=$(echo "$ref" | sed 's/\./_/g')
            local ref_val="${!ref_env}"

            # replace {$ref} with its value
            if [[ -n "$ref_val" ]]; then
                value=${value//\{$ref\}/$ref_val}
            else
                echo "Warning: reference '$ref' not found in YAML file!"
                break
            fi
        done

        # substitue . with _ before exporting
        key_env=$(echo "$key" | sed 's/\./_/g')
        export "$key_env"="$value"
        echo "Variable exported: ${key_env}=${value}"

    done <<< "$vars"
}
#!/bin/sh
# Download the pinned base certificate (W. Kirschenman, MIT License) that this certificate extends.
set -e
curl -fsSL https://raw.githubusercontent.com/willk30/optimization-certificates/ef957ba2ac41b4e8bc748e711f7b478d972b0166/c86-lower/record.cert -o "$(dirname "$0")/base.cert"
